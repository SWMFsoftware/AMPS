#!/usr/bin/env python3
"""Exercise due/stale detection, frozen publications and a real bounded timeout."""
import json
import subprocess
from pathlib import Path
import sys
import tempfile
import time
import unittest
from unittest.mock import patch
from types import SimpleNamespace

# The production dispatcher lives with the FWE26 sampling and scoring APIs.
sys.path.insert(0, str(Path(__file__).resolve().parents[3]/"srcSEP/test"))
import run_fwe26_weekly as weekly


class Weekly(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)

    def test_real_input_set_and_changed_physics_or_scoring(self):
        parents=weekly.names()
        for name in ("srcSEP/util/sep_polarized_wkb_transport.cpp","srcSEP/test/score_fwe26_ensemble.py"):
            self.assertIn(name,parents)
        # Run the real content-addressing step on stored files. A mutation
        # touches a single operand, leaves its pathname intact and changes
        # no configuration metadata or ancestor commit ID.
        tracked=("srcSEP/util/sep_polarized_wkb_transport.cpp","srcSEP/test/score_fwe26_ensemble.py")
        for name in tracked:
            x=self.root/name
            x.parent.mkdir(parents=True,exist_ok=True)
            x.write_bytes((weekly.ROOT/name).read_bytes())
        original=weekly.identity(weekly.inputs(self.root,tracked))
        for name in tracked:
            with self.subTest(changed=name):
                x=self.root/name
                previous=x.read_bytes()
                x.write_bytes(previous+b"\n")
                self.assertNotEqual(original,weekly.identity(weekly.inputs(self.root,tracked)))
                x.write_bytes(previous)
                self.assertEqual(original,weekly.identity(weekly.inputs(self.root,reversed(tracked))))

    def test_cache_is_immutable(self):
        marker=self.root/"inputs.json"
        weekly.immutable(marker,{"layout":"strict"})
        weekly.immutable(marker,{"layout":"strict"})
        with self.assertRaisesRegex(ValueError,"record changed"):
            weekly.immutable(marker,{"layout":"sanitized"})

    def test_budget_terminates_real_process(self):
        started=time.time()
        with self.assertRaises(weekly.WindowEnd):
            weekly.run([sys.executable,"-c","import time; time.sleep(30)"],
                       self.root,self.root/"command.log",started+1.3)
        self.assertLess(time.time()-started,5)
        self.assertTrue((self.root/"command.log").read_text())

    def test_exhausted_window_never_launches(self):
        sentinel=self.root/"run"
        with self.assertRaises(weekly.WindowEnd):
            weekly.run(["touch",sentinel],self.root,self.root/"log",time.time()-1)
        self.assertFalse(sentinel.exists())

    def test_clean_native_common_archive_and_dependency_provenance(self):
        src = self.root / "src/models/sep_common"
        gen = self.root / "build/models/sep_common"
        main = self.root / "build/main/mainlib.a"
        main.parent.mkdir(parents=True)
        gen.mkdir(parents=True)
        (src / "build").mkdir(parents=True)
        objects = []
        for name in ("sep_test_registry", "sep_transport_common"):
            source = name + ".cpp"
            (src / source).write_text(name)
            (gen / source).write_text(name)
            obj = src / ("build/" + name + ".o")
            obj.write_text("compiled " + name)
            objects.append(obj)
            obj.with_suffix(".d").write_text(f"build/{obj.name}: {source}\n")
        for archive in (src / "sep_common.a", main):
            subprocess.run(["ar", "rcs", archive, *objects], check=True)
        weekly.expose_common_build_records(self.root)
        self.assertEqual((gen / "build").resolve(), src / "build")
        (gen / source).write_text("stale generated source")
        with self.assertRaisesRegex(ValueError, "dependency differs"):
            weekly.expose_common_build_records(self.root)
        (gen / source).write_text(name)
        obj.write_text("changed after linking")
        with self.assertRaisesRegex(ValueError, "archive member differs"):
            weekly.expose_common_build_records(self.root)

    def test_scientific_verdict_is_retained(self):
        path=self.root/"score.json"
        for status in ("FAIL","ERROR"):
            with self.subTest(status=status):
                path.write_text(json.dumps(dict(status=status)))
                with self.assertRaises(weekly.ScienceVerdict) as r:
                    weekly.inspect_score(path)
                self.assertEqual(r.exception.status,status)
                self.assertEqual(json.loads(path.read_text())["status"],status)

    def test_four_layout_checkpoint_resume_and_cache(self):
        # This simulates the process interface only. The scheduler must invoke
        # each real production command with the correct allocation and preserve
        # its receipt after cutoff; no generated value is a science reference.
        root=self.root/"checkout"
        root.mkdir()
        (root/"share").mkdir()
        (root/"physics").write_text("wave equation")
        (root/"scorer").write_text("accepted rule")
        names={"physics","scorer"}
        calls=[]
        limited=[True]
        def snapshot(repo,dest,log,end):
            dest.mkdir(parents=True,exist_ok=True)
            for p in repo.iterdir():
                if p.is_file():
                    (dest/p.name).write_bytes(p.read_bytes())
        def child(argv,cwd,log,end):
            argv=list(map(str,argv))
            if argv[0]=="make":
                if argv[-1]=="amps":
                    (cwd/"amps").write_text("frozen native code")
                elif argv[-1].endswith("/fwe26"):
                    ex=Path(argv[-1])
                    ex.write_text("frozen source code")
                    ex.with_suffix(".build.json").write_text("{}")
                calls.append(("make",str(cwd)))
                return
            if argv[0]=="./Config.pl":
                return
            script=Path(argv[2]).name
            op=argv[3]
            if script=="run_fwe26_native_predecessor.py":
                out=Path(op);out.mkdir()
                (out/"FWE24.json").write_text("{}")
            elif script=="compare_fwe26_native.py":
                out=Path(argv[-1])
                weekly.save(out,{"physics_status":"PASS"})
                calls.append((op,"compare"))
            else:
                out=Path(argv[4]);out.mkdir(exist_ok=True)
                if op=="predecessor":
                    (out/"result.json").write_text("{}")
                elif op=="bounded":
                    (out/"coverage.json").write_text("{}")
                elif op=="qualification":
                    layout=out.parent.name
                    if "--freeze-only" in argv or "--seal-only" in argv:
                        weekly.save(out/"attempt.json",{"input_sha256":dict.fromkeys(names,"unused")})
                        calls.append(("seal",layout))
                    else:
                        if limited[0] and layout=="sanitized":
                            raise weekly.WindowEnd()
                        weekly.save(out/"score.json",{"status":"PASS"})
                        if layout.startswith("native"):
                            (out/"publication.json").write_text("{}")
                        calls.append(("score",layout))

        config=SimpleNamespace(store=self.root/"store",jobs=4,seal_only=False)
        with patch.object(weekly,"ROOT",root), patch.object(weekly,"ASSETS",root/"refs"), \
             patch.object(weekly,"names",return_value=names), patch.object(weekly,"git_head",return_value="commit"), \
             patch.object(weekly.shutil,"which",return_value=sys.executable), \
             patch.object(weekly,"expose_common_build_records"), \
             patch.object(weekly,"snapshot",side_effect=snapshot), patch.object(weekly,"run",side_effect=child):
            with self.assertRaises(weekly.WindowEnd):
                weekly.execute(config,time.time()+60)
            self.assertEqual([x[1] for x in calls if x[0]=="seal"],list(weekly.LAYOUTS))
            self.assertEqual([x for x in calls if x[0]=="score"],[("score","strict")])
            builds=sum(x[0]=="make" for x in calls)
            limited[0]=False
            self.assertEqual(weekly.execute(config,time.time()+60)[0],"PASS")
            self.assertEqual(sum(x[0]=="make" for x in calls),builds)
            self.assertEqual([x[1] for x in calls if x[0]=="score"],list(weekly.LAYOUTS))
            total=len(calls)
            self.assertEqual(weekly.execute(config,time.time()+60)[0],"PASS")
            self.assertEqual(calls[total:],[("full","compare")])
            original=weekly.read(config.store/"active.json")["campaign"]
            (root/"physics").write_text("changed wave equation")
            previous=config.store/original/"strict/full/score.json"
            previous.write_text(json.dumps({"status":"FAIL","reference_sha256":weekly.REFERENCE_SHA}))
            with self.assertRaises(weekly.ScienceVerdict):
                weekly.execute(config,time.time()+60)
            self.assertEqual(weekly.read(config.store/"active.json")["campaign"],original)
            # An independent restored fixture now exercises the ordinary case
            # of a previously successful deterministic regression turning due.
            previous.write_text(json.dumps({"status":"PASS","reference_sha256":weekly.REFERENCE_SHA}))
            self.assertEqual(weekly.execute(config,time.time()+60)[0],"PASS")
            current=weekly.read(config.store/"active.json")["campaign"]
            self.assertNotEqual(current,original)
            self.assertTrue((config.store/original/"strict"/"full"/"score.json").is_file())

    def test_registration(self):
        weekly_registry=json.loads((weekly.ROOT/"utility/nightly/runners.long.json").read_text())
        daily=json.loads((weekly.ROOT/"utility/nightly/runners.json").read_text())
        # The other full qualification campaigns may share the long routine.
        # Check the stable runner identity and reject duplicate registration.
        row, = [r for r in weekly_registry["runners"] if r["id"]=="sep-fwe26-qualification"]
        self.assertEqual(row["jobs"],16)
        self.assertLessEqual(row["time_limit_min"],32*60)
        self.assertFalse(any(r["id"]==row["id"] for r in daily["runners"]))


if __name__=="__main__":
    unittest.main()
