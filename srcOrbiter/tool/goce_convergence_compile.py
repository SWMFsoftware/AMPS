#!/usr/bin/env python3
"""Rebuild and verify GOCE particle-count variants of the qualified D3 tree."""

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import shlex
import shutil
import subprocess

from goce_expanded_convergence import LEVELS, PILOT, check_hash
from goce_sampling_convergence import read_json, sha256

SOURCE_SUFFIXES = {".cpp", ".c", ".cc", ".cxx", ".h", ".hpp", ".hxx", ".inc",
                   ".f", ".f90", ".f95", ".dfn", ".cu", ".cuh"}
D3_SETTINGS = ("goce-flight.conf", "input/goce-flight.conf")
WEIGHT_SOURCE = Path("build/pic/pic_weight_time.cpp")
COUNT_CARD = b"ReferenceInjectionParticleNumber="
COMPILED_COUNT = b"double PIC::ParticleWeightTimeStep::maxReferenceInjectedParticleNumber="
RNG_HEADER = Path("build/general/rnd.h")
MT_CONFIG = b"  RND=MERSENNETWISTER\n"
MT_MACRO = b"#define _RND_MODE_ _RND_MODE_MERSENNE_TWISTER_"
NORMAL_FLUX_CONFIG = b"  define AMPS_ORBITER_NORMAL_FLUX _PIC_MODE_ON_\n"
NORMAL_FLUX_MACRO = b"\n#undef AMPS_ORBITER_NORMAL_FLUX\n#define AMPS_ORBITER_NORMAL_FLUX _PIC_MODE_ON_\n"
GLOBAL_CONFIG = Path("build/pic/picGlobal.dfn")
GENERATED_DATE = re.compile(rb"(?m)^//The following changes are added while reading input file\. "
                            rb"\[\d{2}/\d{2}/\d{4}\]$")
GENERATED_GUARDS = re.compile(
    rb"(?m)^[ \t]*/\* AMPS_CHECKMACRO_BEGIN \*/\n"
    rb"(?:[ \t]*#ifndef ([A-Za-z_][A-Za-z_0-9]*)\n"
    rb"[ \t]*#error \"AMPS: \1 is used in a preprocessor expression but is not defined\"\n"
    rb"[ \t]*#endif\n)+[ \t]*/\* AMPS_CHECKMACRO_END \*/\n"
)


def change_count(contents, prefix, level, suffix=b""):
    """Require one occurrence of the qualified setting before substituting."""
    original = prefix + b"500" + suffix
    if contents.count(original) != 1:
        raise ValueError(f"Expected one original setting {original!r}")
    return contents.replace(original, prefix + level.encode("ascii") + suffix)


def generated_sources(tree):
    return {path.relative_to(tree) for path in (tree / "build").rglob("*")
            if path.is_file() and path.suffix.lower() in SOURCE_SUFFIXES}


def build_settings(contents, level, rng, normal_flux=False):
    if level != "500":
        contents = change_count(contents, COUNT_CARD, level)
    additions = b""
    if rng == "mersenne-twister":
        additions += MT_CONFIG
    if normal_flux:
        additions += NORMAL_FLUX_CONFIG
    if additions:
        anchor = b"#General\n"
        if contents.count(anchor) != 1 or MT_CONFIG in contents or NORMAL_FLUX_CONFIG in contents:
            raise ValueError("Expected one unmodified #General configuration block")
        contents = contents.replace(anchor, anchor + additions)
    return contents


def apply_flux_overlay(tree, paths):
    """Overlay only the reviewed Orbiter boundary implementation and its header."""
    if not paths:
        return {}
    paths = [path.resolve(strict=True) for path in paths]
    if (len(paths) != 2 or {path.suffix for path in paths} != {".cpp", ".h"}
            or not any(path.name == "BoundaryInjection.cpp" for path in paths)
            or len({path.parent for path in paths}) != 1):
        raise ValueError("Expected the reviewed BoundaryInjection.cpp and exactly one sibling helper header")
    output = {}
    for source in paths:
        copy = tree / "srcOrbiter" / source.name
        shutil.copyfile(source, copy)
        output[Path("build/main") / source.name] = copy
    return output


def disable_generated_normal_flux(contents):
    block = GENERATED_DATE.pattern + b"\n" + re.escape(NORMAL_FLUX_MACRO) + b"\n"
    filtered, count = re.subn(block, b"", contents)
    if count != 1:
        raise ValueError("Expected a single opt-in normal-flux macro in generated configuration")
    return filtered


def verify_generated_overlay(after, reviewed):
    """Check the only nonphysics edits made by the AMPS macro preprocessor."""
    expected = reviewed.replace(b"$PREFIX:", b"AMPS:")
    if GENERATED_GUARDS.sub(b"", after) != expected:
        raise ValueError("Normal preprocessing of the reviewed overlay produced additional differences")


def audit_build(baseline, tree, level, log, command, rng="default", overlay=None):
    """Compare full generated source content without editing any generated file."""
    original = Path(baseline["executable"]).parent
    check_hash(original / "amps", baseline["executable_sha256"])
    check_hash(original / D3_SETTINGS[0], baseline["production_case_config_sha256"])
    for source in (original, tree):
        for relative, digest in baseline["source_sha256"].items():
            check_hash(source / relative, digest)
        check_hash(source / "input/species.input", baseline["species_sha256"])
        check_hash(source / "share/lib/libSHARE.a", baseline["shared_library_sha256"])
    overlay = overlay or {}
    for relative in D3_SETTINGS:
        expected = build_settings((original / relative).read_bytes(), level, rng, bool(overlay))
        if (tree / relative).read_bytes() != expected:
            raise ValueError(f"Unexpected application configuration difference at {relative}")
    files = generated_sources(original) | overlay.keys()
    if files != generated_sources(tree):
        raise ValueError("Generated source lists differ")
    date_counts = {}
    for path in sorted(files):
        after = (tree / path).read_bytes()
        if path in overlay:
            verify_generated_overlay(after, overlay[path].read_bytes())
            continue
        before = (original / path).read_bytes()
        if path == WEIGHT_SOURCE and level != "500":
            if change_count(before, COMPILED_COUNT, level, b";") != after:
                raise ValueError(f"Unexpected compiled reference count or source change at {path}")
        elif path == RNG_HEADER and rng == "mersenne-twister":
            expected, count = re.subn(rb"(?m)^#define _RND_MODE_ _RND_MODE_DEFAULT_[ \t]*$", MT_MACRO, before)
            if count != 1 or after != expected:
                raise ValueError("Unexpected compiled random generator selection")
        elif before != after or (overlay and path == GLOBAL_CONFIG):
            normalize = b"//The following changes are added while reading input file. [DATE]"
            if overlay and path == GLOBAL_CONFIG:
                after = disable_generated_normal_flux(after)
            check_before, n_before = GENERATED_DATE.subn(normalize, before)
            check_after, n_after = GENERATED_DATE.subn(normalize, after)
            if n_before != n_after or check_before != check_after:
                raise ValueError(f"Unexpected generated source difference at {path}")
            date_counts[str(path)] = n_before
    executable = tree / "amps"
    return dict(baseline, reference_particle_number=float(level), executable=str(executable), rng=rng,
                injection_flux="normal-drift" if overlay else "legacy-total-speed",
                flux_overlay_sha256={str(path.relative_to(tree)): sha256(path) for path in overlay.values()},
                executable_sha256=sha256(executable), build_command=shlex.join(command),
                build_log=str(log), configure_command=f"Normal make regeneration from a D3 snapshot with reference count {level}",
                production_case_config_sha256=sha256(tree / D3_SETTINGS[0]),
                generated_weight_source_sha256=sha256(tree / WEIGHT_SOURCE),
                generated_rng_header_sha256=sha256(tree / RNG_HEADER),
                generated_source_count=len(files), generated_date_comment_counts=date_counts,
                build_script_sha256=sha256(Path(__file__).resolve()))


def copy_source_tree(original, tree):
    """Clone the preserved D3 source and configuration into a new build path."""
    patterns = shutil.ignore_patterns("build", "amps", "run_test_*", "test_*.diff")

    def ignore_top(directory, names):
        # Retain installed libraries and object directories in the copied
        # shared library. AMPS itself gets a freshly generated build tree.
        return patterns(directory, names) if Path(directory) == original else []

    shutil.copytree(original, tree, symlinks=True, ignore=ignore_top)
    for name in ("Makefile.def", "Makefile.conf", "Makefile.local"):
        file = tree / name
        file.write_text(file.read_text().replace(str(original), str(tree)))


def rebuild(out, level, build_jobs, rng, overlay_paths=(), resume=False):
    baseline = read_json(PILOT / "build-N500.json")
    original = Path(baseline["executable"]).parent
    tree = out / f"tree-N{level}"
    out.mkdir(parents=True, exist_ok=True)
    target = out / f"build-N{level}.json"
    if target.exists():
        raise ValueError(f"Refusing to overwrite a qualified receipt {target}")
    if resume:
        overlay = {Path("build/main") / source.name: tree / "srcOrbiter" / source.name for source in overlay_paths}
        for source in overlay_paths:
            check_hash(overlay[Path("build/main") / source.name], sha256(source))
    else:
        copy_source_tree(original, tree)
        overlay = apply_flux_overlay(tree, overlay_paths)
    for config in D3_SETTINGS:
        file = tree / config
        expected = build_settings((original / config).read_bytes(), level, rng, bool(overlay))
        if resume:
            if file.read_bytes() != expected:
                raise ValueError(f"Interrupted build configuration has changed at {file}")
        else:
            file.write_bytes(expected)
    command = ["make", f"-j{build_jobs}", "amps", "LINK_SWMF_SHARED_LIB=on"]
    log = out / f"build-N{level}.log"
    if resume:
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        log = out / f"build-N{level}-resume-{stamp}.log"
    with log.open("x") as stream:
        subprocess.run(command, check=True, cwd=tree, stdout=stream, stderr=subprocess.STDOUT)
    receipt = audit_build(baseline, tree, level, log, command, rng, overlay)
    with target.open("x") as stream:
        json.dump(receipt, stream, indent=2, allow_nan=False)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("level", choices=LEVELS)
    parser.add_argument("--make-jobs", type=int, default=6)
    parser.add_argument("--rng", choices=("default", "mersenne-twister"), default="default")
    parser.add_argument("--normal-flux-overlay", type=Path, nargs=2, default=(), metavar=("BOUNDARY_CPP", "HELPER_H"))
    parser.add_argument("--resume-existing", action="store_true")
    args = parser.parse_args()
    if args.make_jobs < 1:
        parser.error("--make-jobs must be positive")
    if args.normal_flux_overlay and args.rng != "mersenne-twister":
        parser.error("The corrected study jointly requires the normal-flux implementation and MT")
    rebuild(args.output.resolve(), args.level, args.make_jobs, args.rng, args.normal_flux_overlay, args.resume_existing)


if __name__ == "__main__":
    main()
