#!/usr/bin/env python3
"""Adversarial coverage and scoring tests. These constructed numbers exercise
the statistical machinery only; they are never used as simulator evidence.
"""
import copy
import json
import math
from pathlib import Path
import tempfile
import unittest

import numpy as np

import score_fwe26_ensemble as score


def write_json(path, obj):
    path.write_text(json.dumps(obj))


def arrange(directory, partitions):
    directory.mkdir(exist_ok=True)
    spec = dict(schema=1, test="FWE26", mode="bounded", layout="strict", seed=9,
        binary_sha256="a"*64, reference_sha256=None, input_sha256={"build":"a"*64},
        sizes={"64":16,"256":16}, jobs=[])
    files = []
    for n in (64,256):
        for part in range(partitions):
            start, end = part*16//partitions, (part+1)*16//partitions
            j = dict(n=n, begin=start, count=end-start)
            data = directory/f"N{n}-{start}.csv"
            # Deliberately distinct signed updates and two different CDFs.
            rows = []
            for i in range(start,end):
                obs = [1+i/16, 1-i/32, i*i*1e-35, 2-i/24, 1+i/40, -i*1e-34]
                rows.append(",".join(map(str,[i,*obs, 0,0,i+1,i,0,0])))
            data.write_text(",".join(score.ENGINE_COLUMNS)+"\n"+"\n".join(rows)+"\n")
            spec["jobs"].append(j)
            files.append((j,data))
    spec["jobs"].reverse()  # MPI returns groups in a different completion order.
    manifest = directory/"attempt.json"
    write_json(manifest,spec)
    for j,data in files:
        write_json(data.with_suffix(".json"),dict(job=j,csv_sha256=score.digest(data),
                   manifest_sha256=score.digest(manifest)))
    return directory


class Coverage(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.path = arrange(self.root/"shards",2)

    def test_one_two_eight(self):
        one = score.read_ensemble(arrange(self.root/"single",1))
        two = score.read_ensemble(self.path)
        eight = score.read_ensemble(arrange(self.root/"eight",8))
        self.assertEqual(one[2],two[2])
        self.assertEqual(one[2],eight[2])
        for n in (64,256):
            self.assertTrue(np.array_equal(one[1][n],two[1][n]))
            self.assertTrue(np.array_equal(one[1][n],eight[1][n]))

    def test_missing_receipt(self):
        (self.path/"N256-8.json").unlink()
        with self.assertRaisesRegex(ValueError,"missing"):
            score.read_ensemble(self.path)

    def test_duplicate_job(self):
        p=self.path/"attempt.json"
        s=score.load(p)
        s["jobs"].append(s["jobs"][0])
        write_json(p,s)
        with self.assertRaisesRegex(ValueError,"overlap"):
            score.read_ensemble(self.path)

    def test_range_gap(self):
        p=self.path/"attempt.json"
        s=score.load(p)
        s["jobs"][0]["begin"]+=1
        write_json(p,s)
        with self.assertRaisesRegex(ValueError,"gap"):
            score.read_ensemble(self.path)

    def test_wrong_seed(self):
        p=self.path/"attempt.json"
        s=score.load(p)
        s["seed"]+=1
        write_json(p,s)
        with self.assertRaisesRegex(ValueError,"stale shard"):
            score.read_ensemble(self.path)

    def test_foreign_attempt(self):
        foreign=arrange(self.root/"foreign",2)
        p=foreign/"attempt.json"
        manifest=score.load(p)
        manifest["attempt"]=2
        write_json(p,manifest)
        target=self.path/"N256-0.json"
        foreign_receipt=score.load(foreign/"N256-0.json")
        foreign_receipt["manifest_sha256"]=score.digest(p)
        write_json(target,foreign_receipt)
        with self.assertRaisesRegex(ValueError,"stale shard"):
            score.read_ensemble(self.path)

    def test_altered_data(self):
        p=self.path/"N256-8.csv"
        p.write_bytes(p.read_bytes()+b"\n")
        with self.assertRaisesRegex(ValueError,"stale shard"):
            score.read_ensemble(self.path)

    def test_hashed_but_repeated_id(self):
        p=self.path/"N64-8.csv"
        data=p.read_text().replace("\n9,","\n8,")
        p.write_text(data)
        receipt=score.load(p.with_suffix(".json"))
        receipt["csv_sha256"]=score.digest(p)
        write_json(p.with_suffix(".json"),receipt)
        with self.assertRaisesRegex(ValueError,"replica ID"):
            score.read_ensemble(self.path)

    def test_short_attempt_cannot_qualify(self):
        p=self.path/"attempt.json"
        s=score.load(p)
        s["mode"]="qualification"
        write_json(p,s)
        with self.assertRaisesRegex(ValueError,"underpowered"):
            score.read_ensemble(self.path)


class Estimators(unittest.TestCase):
    def test_fourth_moment_and_si(self):
        with tempfile.TemporaryDirectory() as tmp:
            _,data,_=score.read_ensemble(arrange(Path(tmp)/"groups",2))
        factor=3.25
        stats=score.summarize(data,False,factor)["64"]["stats"]
        x=[float(v)*factor for v in data[64][:,1]]
        mean=math.fsum(x)/len(x)
        m2=math.fsum((v-mean)**2 for v in x)/len(x)
        m4=math.fsum((v-mean)**4 for v in x)/len(x)
        n=len(x)
        self.assertAlmostEqual(stats["N_var_plus_T"]["value"],64*m2*n/(n-1))
        self.assertAlmostEqual(stats["N_var_plus_T"]["se"],64*math.sqrt((m4-(n-3)*m2*m2/(n-1))/n))

    def setUp(self):
        self.engine={}
        for n in score.SIZES:
            rows={q+"_"+t:{"value":0.1, "se":1e-6} for t in score.TIMES
                  for q in (*score.MEANS,"N_var_plus")}
            self.engine[str(n)]={"stats":rows,"counters":{"depletions":0}}
        self.reference={"ensembles":copy.deepcopy(self.engine),
                        "mde_means":dict.fromkeys(score.MEANS,0.2)}

    def test_complete_pass(self):
        status, rows=score.compare(self.engine,self.reference)
        self.assertEqual(status,"PASS")
        self.assertEqual(len({(x["population"],x["time"],x["quantity"]) for x in rows}),16)
        for x in rows:
            self.assertEqual(x["six_se"],6*math.hypot(1e-6,1e-6))

    def test_each_coordinate_can_fail(self):
        for n in score.SIZES:
            for t in score.TIMES:
                for q in (*score.MEANS,"N_var_plus"):
                    with self.subTest(n=n,t=t,q=q):
                        broken=copy.deepcopy(self.engine)
                        broken[str(n)]["stats"][q+"_"+t]["value"]+=0.1
                        status,rows=score.compare(broken,self.reference)
                        self.assertEqual(status,"FAIL")
                        self.assertEqual(sum(not x["agreement_ok"] for x in rows),1)

    def test_underpowered_is_error_even_at_zero_difference(self):
        self.reference["mde_means"]["dvar"]=1e-7
        status,rows=score.compare(self.engine,self.reference)
        self.assertEqual(status,"ERROR")
        self.assertEqual(sum(not x["power_ok"] for x in rows),4)

    def test_either_depletion_is_error(self):
        for arm in [self.engine,self.reference["ensembles"]]:
            arm["64"]["counters"]["depletions"]=1
            self.assertEqual(score.compare(self.engine,self.reference)[0],"ERROR")
            arm["64"]["counters"]["depletions"]=0


if __name__=="__main__":
    unittest.main()
