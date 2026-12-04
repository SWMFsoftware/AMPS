"""Unit controls for strict per-handler declarations and lexical scoping."""
import importlib.util
import json
import os
from pathlib import Path
import tempfile
import unittest

root = Path(__file__).resolve().parents[3]
spec = importlib.util.spec_from_file_location("amps_define_registry",root/"utility/validate_deck_defines.py")
registry = importlib.util.module_from_spec(spec)
spec.loader.exec_module(registry)


class ScopedDefines(unittest.TestCase):
    # These small files exercise the registry independently of the compiler.
    # The second application's real definition and the commented-out name
    # are deliberately plausible false matches for a whole-tree text search.
    # Exact source-deck and native compiler controls live in run_define_guards.
    def setUp(self):
        d=tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        old=os.getcwd()
        self.addCleanup(os.chdir,old)
        os.chdir(d.name)
        self.root=Path.cwd()
        self.owner=Path("test/study")
        self.owner.mkdir(parents=True)
        self.app=self.owner/"amps-defines.json"
        self.build=Path("build")
        self.build.mkdir()
        for name in ("src/pic/picGlobal.dfn","src/meshAMR/meshAMRdef.h","src/models/exosphere/Exosphere.dfn",
                     "test/study/App.dfn","test/other/Other.dfn"):
            p=Path(name);p.parent.mkdir(exist_ok=True,parents=True);p.touch()
        (self.owner/"App.dfn").write_text("/* #define COMMENTED 1 */\n#define SHAPE(x) ((x)+1)\n#define FLAG 0\n")
        (Path("test/other/Other.dfn")).write_text("#define UNRELATED 1\n")
        self.data=dict(version=1,default_headers={"general":["App.dfn"]},declarations=[
            dict(name="FLAG",handler="general",owner=str(self.owner),kind="compat-only",
                 allowed_values=["( 1 )"],source="test/study/App.dfn:3")])
        self.app.write_text(json.dumps(self.data))
        self.deck=Path("deck.input");self.deck.write_text("unit manifest fixture\n")
        self.manifest=Path("manifest.json");self.manifest.write_text(json.dumps(dict(
            version=1,project=str(self.owner),input_sha256=registry.sha(self.deck))))

    def configure(self,line):
        # Reproduce the native alternating location/directive structure.
        # This tests the reader and its per-handler policy. The separate
        # configure campaign also exercises the actual include expansion.
        lines=["#main","ProjectSourceDirectory=test/study","#endmain","#General",line,"#endGeneral"]
        assembled=Path("deck.Assembled")
        assembled.write_text("".join(f"{i} deck.input\n{s}\n" for i,s in enumerate(lines,1)))
        registry.configure(self.manifest,self.deck,assembled,self.build)

    def test_forbidden_even_with_header_default(self):
        self.configure("DEFINE FLAG (1)")
        with self.assertRaisesRegex(ValueError,"forbidden compat-only"):
            self.configure("DEFINE FLAG (0)")

    def test_ownership_and_duplicates(self):
        self.data["declarations"]*=2
        self.app.write_text(json.dumps(self.data))
        with self.assertRaisesRegex(ValueError,"duplicate application declaration"):
            self.configure("DEFINE FLAG (1)")
        self.app.write_text('{"version":1,"version":1}')
        with self.assertRaisesRegex(ValueError,"duplicate JSON key"):
            self.configure("DEFINE FLAG (1)")
        self.data["declarations"]=[]
        self.data["default_headers"]={"general":["../other/Other.dfn"]}
        self.app.write_text(json.dumps(self.data))
        with self.assertRaisesRegex(ValueError,"escapes selected directory"):
            self.configure("DEFINE UNRELATED 1")

    def test_lexical_and_handler_scope(self):
        self.configure("DEFINE SHAPE(x) ((x)+2)")
        for name in ("COMMENTED","UNRELATED"):
            with self.assertRaisesRegex(ValueError,"unknown define for selected build"):
                self.configure(f"DEFINE {name} 1")
        with self.assertRaisesRegex(ValueError,"unknown define in target file"):
            self.configure("DEFINELOCATION(meshAMR/meshAMRdef.h) FLAG (1)")

    def test_wrong_manifest_and_missing_registry_header(self):
        self.deck.write_text("wrong\n")
        with self.assertRaisesRegex(ValueError,"SHA-256 mismatch"):
            self.configure("DEFINE FLAG (1)")
        self.deck.write_text("unit manifest fixture\n")
        self.data["default_headers"]["general"].append("Absent.dfn")
        self.app.write_text(json.dumps(self.data))
        with self.assertRaisesRegex(ValueError,"missing registry source"):
            self.configure("DEFINE FLAG (1)")
