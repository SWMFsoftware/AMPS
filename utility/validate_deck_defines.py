"""Scoped validation of DEFINE directives in an assembled AMPS study deck.

ampsConfig.pl invokes this only when a harness supplies a manifest pinning
both the selected application and the SHA-256 of the actual input deck.
The normal Perl handlers retain responsibility for writing overrides.

This is the configure-time half of the study guard. It establishes which
handler owns each exact C macro and where the permitted spelling came from.
It emits two files in the generated build tree. The JSON records the input,
owners and source hashes. The header checks the final expansions after the
driver's includes. Runtime choices such as a current estimator selected by
the application are checked later by the first-solve receipt.
"""
import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

IDENT = r"[A-Za-z_][A-Za-z_0-9]*"
# Keep token boundaries: "A B" and "AB" differ, while "( 1 )" and "(1)" agree.
TOKEN = re.compile(r'''(?:L|u8|u|U)?"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'|[A-Za-z_]\w*|(?:\d|\.\d)(?:[EePp][+-]|[\w.])*|##|<<=?|>>=?|->\*?|\.\.\.|[+\-&|]{2}|[!<>=*/%&|^+\-]=|::|[^\s]''')
HANDLERS = {"general", "mesh", "exosphere.pl", "cg.pl", "hartley2.pl", "tempel1.pl"}
EXTERNAL = {"exosphere.pl": "exosphere.pl", **{"input/"+h: h for h in ("cg.pl","hartley2.pl","tempel1.pl")}}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key {key}")
        result[key] = value
    return result


def load(path):
    return json.loads(path.read_text(encoding="utf-8"),object_pairs_hook=unique_object)


def exact_keys(data, keys):
    if not isinstance(data,dict) or set(data)!=set(keys):
        raise ValueError(f"expected keys {sorted(keys)}, got {data!r}")


def below(directory, name):
    """Resolve symlinks as well: a path within an unrelated owner's headers
    must not authorize a define in this application."""
    if not isinstance(name,str) or not name or Path(name).is_absolute():
        raise ValueError(f"invalid registry path {name!r}")
    path = (directory/name).resolve()
    if directory.resolve() not in path.parents:
        raise ValueError(f"registry path escapes selected directory: {name}")
    if not path.is_file():
        raise ValueError(f"missing registry source {path}")
    return path


def header_names(path):
    # Follow the preprocessor's backslash-newline joining before extracting
    # literal directive names. Finding a name here establishes eligibility.
    # Conditional compilation and overriding a value later in the include
    # chain are checked by the generated assertions in the actual build.
    lines = path.read_text(errors="replace").replace("\\\n","")
    # Strip comments but leave quoted literals intact; a line inside a block
    # comment cannot turn a misspelled override into a declared identifier.
    stripped = re.sub(r'''("(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*')|/\*.*?\*/|//[^\n]*''',
                      lambda m: m[1] if m[1] else "\n"*m[0].count("\n")+" ", lines,
                      flags=re.S)
    return set(re.findall(r"^[ \t]*#[ \t]*define[ \t]+("+IDENT+r")\b",stripped,re.M))


def deck_entries(assembled):
    # AssambleInputFile emits a location followed by the logical directive.
    # A missing partner would attribute an override to the wrong input line.
    lines = assembled.read_text().splitlines()
    if len(lines)%2:
        raise ValueError("truncated assembled deck")
    for stamp,directive in zip(lines[::2],lines[1::2]):
        number,source = stamp.split(maxsplit=1)
        yield f"{source}:{int(number)}",directive.strip()


def configure(manifest_path, deck, assembled, build):
    root = Path.cwd().resolve()
    manifest = load(manifest_path)
    exact_keys(manifest, ("version","project","input_sha256"))
    if type(manifest["version"]) is not int or manifest["version"]!=1 or manifest["input_sha256"]!=sha(deck):
        raise ValueError("strict define manifest version or input SHA-256 mismatch")
    entries=list(deck_entries(assembled))
    project=None
    section=None
    # An outer manifest naming the wrong application would otherwise validate
    # this deck against a different driver's declarations. Reconstruct the
    # selected project from the #Main section independently.
    for location,text in entries:
        if text.startswith("#"):
            section=text.split()[0].lower()
        match=re.fullmatch(r"ProjectSourceDirectory\s*=\s*(\S+)",text,re.I)
        if section=="#main" and match:
            project=(root/match[1]).resolve()
    if project is None or root not in project.parents or project.relative_to(root).as_posix()!=manifest["project"]:
        raise ValueError("strict define manifest project mismatch")
    owner=project.relative_to(root).as_posix()
    path=project/"amps-defines.json"
    registry=load(path) if path.is_file() else {"version":1,"default_headers":{},"declarations":[]}
    exact_keys(registry, ("version","default_headers","declarations"))
    if type(registry["version"]) is not int or registry["version"]!=1:
        raise ValueError("unknown application declaration registry version")
    if not isinstance(registry["default_headers"],dict) or not isinstance(registry["declarations"],list):
        raise ValueError("invalid application declaration registry")
    # Each Perl handler writes a particular set of defaults. For example,
    # _TARGET_ in the SW-1 exosphere block belongs to exosphere.pl. A matching
    # definition anywhere else in the repository says nothing about that
    # handler. A project's extra headers are restricted to its own directory.
    base={"general":[root/"src/pic/picGlobal.dfn",root/"src/meshAMR/meshAMRdef.h"],
          "mesh":[root/"src/meshAMR/meshAMRdef.h"],
          "exosphere.pl":[root/"src/models/exosphere/Exosphere.dfn"]}
    for name in ("cg.pl","hartley2.pl","tempel1.pl"):
        base[name]=[project/"Comet.dfn"]
    for handler,files in registry["default_headers"].items():
        if handler not in HANDLERS or not isinstance(files,list):
            raise ValueError(f"invalid header list for handler {handler}")
        base[handler].extend(below(project,f) for f in files)
    declarations={}
    # A presence flag such as AMPS_SW1_PURE_ORBIT selects a compiled driver
    # with #ifdef, so spelling the name with value 0 would still enable it.
    # A compat-only token can retain a deck's historical spelling while the
    # separate physical mesh check verifies its cell widths. In both cases
    # the allowed replacement tokens apply even when a header has a default.
    for d in registry["declarations"]:
        exact_keys(d,("handler","name","owner","kind","allowed_values","source"))
        name=d["name"]
        if (d["owner"]!=owner or d["handler"] not in HANDLERS or d["kind"] not in ("value","presence","compat-only")
                or not re.fullmatch(IDENT,name) or not isinstance(d["allowed_values"],list)
                or not d["allowed_values"] or any(not isinstance(v,str) for v in d["allowed_values"])):
            raise ValueError(f"invalid application declaration {name}")
        key=(d["handler"],name)
        if key in declarations:
            raise ValueError(f"duplicate application declaration {key}")
        ref,number=d["source"].rsplit(":",1)
        if not (0<int(number)<=len(below(root,ref).read_text().splitlines())):
            raise ValueError(f"invalid application source line {d['source']}")
        declarations[key]=d

    # Choose each external handler by its resolved repository path, not by a
    # coincidental basename such as another project's exosphere.pl.
    handlers=set()
    overrides=[]
    indexed={}
    for location,text in entries:
        if text.startswith("#"):
            fields=text.split(maxsplit=1)
            keyword=fields[0].lower()
            section={"#general":"general","#mesh":"mesh"}.get(keyword)
            if keyword=="#block":
                block=(build/fields[1]).resolve()
                section=EXTERNAL.get(str(block.relative_to(root)) if root in block.parents else "", "unregistered-block")
            continue
        directive=re.match(r"^(defineLocation|define)(?=\s|\()\s*(.*)$",text,re.I)
        if not directive:
            continue
        if section not in HANDLERS:
            raise ValueError(f"unexpected define handler at {location}: {section}")
        handlers.add(section)
        dest=None
        rest=directive[2]
        if directive[1].lower()=="definelocation":
            # This directive writes one named file. Search that exact source
            # template only. An ordinary DEFINE uses the handler's declared
            # header set or a declaration owned by the selected application.
            loc=re.fullmatch(r"\(\s*([^()\s]+)\s*\)\s*(.+)",rest)
            if not loc:
                raise ValueError(f"malformed DEFINELOCATION at {location}")
            dest,rest=loc.groups()
            target=below(project,dest[5:]) if dest.startswith("main/") else below(root/"src",dest)
        macro=re.fullmatch("("+IDENT+r")(\([^()\s]*\))?(?:\s+(.*))?",rest)
        if not macro:
            raise ValueError(f"malformed define at {location}: {rest}")
        name,args,replacement=macro.groups()
        value=replacement or ""
        declaration=declarations.get((section,name)) if dest is None else None
        headers = [target] if dest else base[section]
        for header in headers:
            if header not in indexed:
                indexed[header]=header_names(header)
        matches=[p for p in headers if name in indexed[p]]
        if not matches and not declaration:
            message=f"unknown define in target file {dest}" if dest else "unknown define for selected build"
            raise ValueError(f"{message}: {name} ({section}, {location})")
        if declaration and not any(TOKEN.findall(value)==TOKEN.findall(v) for v in declaration["allowed_values"]):
            raise ValueError(f"forbidden {declaration['kind']} value for {name} at {location}: {value}")
        source=declaration["source"] if declaration else str(matches[0].relative_to(root))
        overrides.append(dict(owner=owner,name=name,arguments=args or "",value=value,handler=section,
            location=location,destination=dest,matched_source=source,effective_check="compiler expansion at consumer"))
    # Assembled inputs can include other decks and each statement retains its
    # original filename. Pin those files as well as the top-level input.
    sources=sorted({where.rsplit(":",1)[0] for where,_ in entries})
    evidence=dict(version=1,project=owner,input_sha256=sha(deck),manifest_sha256=sha(manifest_path),
                  assembled_sha256=sha(assembled),included_sources={s:sha(Path(s)) for s in sources},
                  declaration_path=str(path.relative_to(root)),declaration_sha256=sha(path) if path.exists() else None,
                  headers={h:[dict(path=str(p.relative_to(root)),sha256=sha(p)) for p in base[h]]
                           for h in sorted(handlers)},overrides=overrides)
    # Compile the values after all generated overrides and regular includes.
    # Stringifying *expanded* preprocessing tokens catches a later default
    # overriding the deck when a separately included driver header is active.
    checks=['#include <string_view>', '#define AMPS_CFG_STR_I(...) #__VA_ARGS__',
            '#define AMPS_CFG_STR(...) AMPS_CFG_STR_I(__VA_ARGS__)']
    if "exosphere.pl" in handlers:
        checks.append('#include "Exosphere.dfn"')
    if handlers.intersection({"cg.pl","hartley2.pl","tempel1.pl"}):
        checks.append('#include "Comet.dfn"')
    latest={(r["handler"],r["name"]):r for r in overrides}
    # The native handler can override a name more than once in input order.
    # Keep every occurrence in the audit trail and check the last requested
    # replacement for that handler in the compiler. Expand both sides before
    # stringification so symbolic aliases resolve using the build's values.
    for (handler,name),r in latest.items():
        checks.extend([f'#ifndef {name}', f'#error "inactive strict define {name}"','#endif',
            f'static_assert(std::string_view(AMPS_CFG_STR({name}{r["arguments"]})) == '
            f'AMPS_CFG_STR({r["value"]}), "ineffective strict define {name}");'])
    for key,d in declarations.items():
        if d["kind"]=="presence" and key not in latest:
            checks.extend([f'#ifdef {d["name"]}',f'#error "unexpected presence flag {d["name"]}"','#endif'])
    (build/"define-registry-check.h").write_text("\n".join(checks)+"\n")
    (build/"define-registry.json").write_text(json.dumps(evidence,indent=2)+"\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for option in ("manifest","deck","assembled","build"):
        parser.add_argument("--"+option,type=Path,required=True)
    try:
        configure(**{("manifest_path" if k=="manifest" else k):v for k,v in vars(parser.parse_args()).items()})
    except (ValueError,OSError,TypeError,KeyError) as exc:
        sys.exit(f"AMPS strict configuration ERROR: {exc}")
