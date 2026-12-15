#!/usr/bin/env python3
"""Acquire GOCE files from an ESA catalogue manifest and optionally bundle them."""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
from pathlib import Path
import re
import sys
import tarfile
from tempfile import TemporaryDirectory
from urllib.parse import urlencode, urlsplit
import zlib


ESA_CATALOGUE = "https://goce-ds.eo.esa.int/oads/access/"
PRODUCT_PATH = re.compile(
    r"/oads/access/collection/(GOCE_Level_[12])/productinfo/"
    r"(GO_[A-Za-z0-9_]+\.TGZ)"
)
DOWNLOAD_TIMEOUT_MS = 60_000
SIGN_IN_TIMEOUT_MS = 180_000


def read_products(manifest, include_optional):
    with manifest.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    products = {}
    for row in rows:
        if row["role"] != "core" and not include_optional:
            continue
        filename = row["filename"]
        info = urlsplit(row["product_info_url"])
        match = PRODUCT_PATH.fullmatch(info.path)
        if (
            info.scheme != "https"
            or info.netloc != "goce-ds.eo.esa.int"
            or not match
            or match.group(2) != filename
        ):
            raise ValueError(f"Unexpected ESA product URL for {filename}")
        if filename in products:
            raise ValueError(f"Duplicate manifest entry for {filename}")
        row["collection"] = match.group(1)
        products[filename] = row
    if not products:
        raise ValueError("No matching products in the manifest")
    return products


def verify_archive(path, row):
    stem = Path(row["filename"]).stem
    if row["product_type"] in ("SST_RIN_1B", "SST_PSO_2_"):
        required = {stem + ".HDR", stem + ".DBL"}
    else:
        required = {stem + ".EEF"}
    try:
        with gzip.open(path, "rb") as stream:
            with tarfile.open(fileobj=stream, mode="r|") as archive:
                found = {
                    Path(member.name).name
                    for member in archive
                    if member.isfile() and member.size > 0
                }
            # Read through the gzip trailer to check the CRC and size.
            while stream.read(1024 * 1024):
                pass
    except (EOFError, OSError, tarfile.TarError, zlib.error) as error:
        raise ValueError(f"Invalid archive {path.name}. {error}") from error
    if required - found:
        raise ValueError(f"{path.name} is missing {', '.join(sorted(required - found))}")


def download_missing(directory, products, browser_channel):
    try:
        from playwright.sync_api import Error, TimeoutError, sync_playwright
    except ImportError as error:
        raise ValueError("Install Python Playwright for --download") from error

    directory.mkdir(parents=True, exist_ok=True)
    with sync_playwright() as playwright, TemporaryDirectory(dir=directory) as staging:
        try:
            browser = playwright.chromium.launch(channel=browser_channel, headless=False)
        except Error as error:
            raise ValueError(f"Could not start the Chromium channel {browser_channel}") from error
        try:
            context = browser.new_context(accept_downloads=True)
            page = context.new_page()
            page.goto(ESA_CATALOGUE, wait_until="domcontentloaded")
            print("Click Login and sign in at ESA in the Chrome window.", flush=True)
            try:
                page.locator("#header .loginname").filter(
                    has_not_text="Not signed in"
                ).wait_for(timeout=SIGN_IN_TIMEOUT_MS)
            except TimeoutError as error:
                raise ValueError("ESA sign-in was not completed. Rerun to try again.") from error
            for number, (filename, row) in enumerate(products.items(), 1):
                print(f"[{number}/{len(products)}] {filename}", flush=True)
                query = urlencode({"r": "showAsProductList", "s": filename})
                search = f"collection/{row['collection']}/searchbyfilename?{query}"
                try:
                    page.goto(ESA_CATALOGUE + search, wait_until="domcontentloaded")
                    status = page.locator("#header .loginname")
                    if status.count() != 1 or status.inner_text().strip() == "Not signed in":
                        raise ValueError("ESA sign-in is required. Rerun and sign in again.")
                    link = page.locator("#productList").get_by_role(
                        "link", name="Download Product", exact=True
                    )
                    if link.count() != 1:
                        raise ValueError(f"Expected one ESA download link for {filename}")
                    with page.expect_download(timeout=DOWNLOAD_TIMEOUT_MS) as pending:
                        link.click()
                    item = pending.value
                    temporary = Path(staging) / filename
                    item.save_as(temporary)
                    item.delete()
                except Error as error:
                    raise ValueError(
                        f"ESA download did not complete for {filename}. "
                        "Check the browser sign-in and collection access, then rerun."
                    ) from error
                verify_archive(temporary, row)
                (directory / filename).hardlink_to(temporary)
                temporary.unlink()
        except Error as error:
            raise ValueError("Could not open the ESA catalogue in the browser") from error
        finally:
            browser.close()


def write_bundle(bundle, directory, manifest, products):
    if bundle.exists():
        raise ValueError(f"Bundle already exists at {bundle}")
    bundle.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=bundle.parent) as staging:
        temporary = Path(staging) / "goce.tar"
        with tarfile.open(temporary, mode="w") as output:
            checksums = []
            for filename in products:
                path = directory / filename
                digest = hashlib.sha256()
                with path.open("rb") as stream:
                    for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                        digest.update(chunk)
                    stream.seek(0)
                    output.addfile(output.gettarinfo(str(path), arcname=filename), stream)
                checksums.append(f"{digest.hexdigest()}  {filename}\n")
            output.add(manifest, arcname="goce-flight-archive-list.csv")
            data = "".join(checksums).encode("ascii")
            info = tarfile.TarInfo("SHA256SUMS")
            info.size = len(data)
            output.addfile(info, io.BytesIO(data))
        bundle.hardlink_to(temporary)
    print(f"Bundled {len(products)} archives in {bundle}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--directory", type=Path, default=Path.home() / "Downloads")
    parser.add_argument("--include-optional", action="store_true")
    parser.add_argument("--download", action="store_true", help="sign in and fetch missing files")
    parser.add_argument("--browser-channel", default="chrome", help="Playwright Chromium channel")
    parser.add_argument("--bundle", type=Path, help="write a tar of the selected complete set")
    args = parser.parse_args()

    try:
        products = read_products(args.manifest, args.include_optional)
        existing = Counter()
        missing = {}
        for filename, row in products.items():
            path = args.directory / filename
            if path.exists():
                verify_archive(path, row)
                existing[row["product_type"]] += 1
            else:
                missing[filename] = row
        for kind, count in sorted(Counter(row["product_type"] for row in products.values()).items()):
            print(f"{kind}  {existing[kind]}/{count} verified")
        print(f"{len(products) - len(missing)} verified, {len(missing)} missing in {args.directory}")

        if args.download and missing:
            download_missing(args.directory, missing, args.browser_channel)
            missing.clear()
            print(f"{len(products)} archives verified")
        if args.bundle:
            if missing:
                raise ValueError(f"Bundle requires {len(missing)} more archives")
            write_bundle(args.bundle, args.directory, args.manifest, products)
    except (KeyError, EOFError, OSError, ValueError) as error:
        print(f"GOCE acquisition stopped. {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
