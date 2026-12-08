#!/usr/bin/env python3
"""Fault checks of the FWE29/FWE31 report reader using explicitly labelled protocol fixtures."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from compare_fwe24_layouts import FWE31_SOURCE_TABLES, FWE29_SOURCE_TABLES, FWE29_TABLES, native_layout, receipts, source_tables


class LedgerReport(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def write_tables(self, directory, names):
        directory.mkdir(parents=True, exist_ok=True)
        for name in names:
            (directory / name).write_text("SOFTWARE READER FIXTURE ONLY,"+name+"\n")

    def test_exact_source_inventory_and_content(self):
        for case, names in FWE29_SOURCE_TABLES.items():
            self.write_tables(self.root/case,names)
        files = source_tables(self.root, "FWE29")
        baseline, first_digest = receipts(files, FWE29_TABLES)
        f = self.root/"L1-X"/"FWE29-L1-X.csv"
        f.write_text("CHANGED SOFTWARE RECORD\n")
        changed, second_digest = receipts(files, FWE29_TABLES)
        self.assertNotEqual(first_digest, second_digest)
        self.assertEqual([k for k in changed if changed[k] != baseline[k]], [f.name])
        f.rename(self.root/"L1-S"/f.name)
        with self.assertRaisesRegex(ValueError, "misplaced"):
            source_tables(self.root, "FWE29")

    def test_fwe31_seed_and_complete_group_membership(self):
        names = set.union(*FWE31_SOURCE_TABLES.values())
        directory = self.root/"replicate-0"
        self.write_tables(directory, names)
        paths = sorted(directory.glob("*.csv"))
        _, digest = receipts(paths, names)
        fields = ["mpi_rank_0=status=PASS", "seed=917", f"configuration=test_artifact_directory={directory}",
                  f"configuration=scientific_csv_sha256={digest}", "metric=protocol-only"]
        fields.extend(f"configuration=case_{c}=PASS" for c in FWE31_SOURCE_TABLES)
        fields.extend("artifact="+str(p) for p in paths)
        report = self.root/"native.json"
        def check(row):
            report.write_text(json.dumps({"exit_code": 0, "results": [
                {"id": "FWE31", "status": "PASS", "configuration": [";".join(row)], "seed": 917}]}))
            return native_layout(report, 1, "FWE31", names)
        self.assertEqual(len(check(fields)), 1)
        with self.assertRaisesRegex(ValueError, "missing successful"):
            native_layout(report, 1, "FWE31", names, 918)
        self.assertEqual(len(native_layout(report, 1, "FWE31", names, 917)), 1)
        # A repeated descriptor's top-level seed is null. All scientific
        # fields come from the invocation with the requested stream key.
        data=json.loads(report.read_text())
        child=data["results"][0]
        data["results"]=[{"id":"FWE31","status":"PASS","seed":None,
                          "invocations":[{"replicate_index":0,"result":child}]}]
        report.write_text(json.dumps(data))
        self.assertEqual(len(native_layout(report,1,"FWE31",names,917)),1)
        with self.assertRaisesRegex(ValueError, "metric/seed"):
            check([f if f!="seed=917" else "seed=123" for f in fields])
        with self.assertRaisesRegex(ValueError, "missing, duplicated"):
            check([f for f in fields if f!="configuration=case_X1=PASS"])

    def test_native_requires_own_files_and_five_individual_verdicts(self):
        rank0 = self.root/"replicate-0"
        ranks = [rank0, rank0/"rank-1"]
        configs = []
        for index, directory in enumerate(ranks):
            self.write_tables(directory, FWE29_TABLES)
            paths = sorted(directory.glob("*.csv"))
            _, digest = receipts(paths, FWE29_TABLES)
            configs.append(";".join([f"mpi_rank_{index}=status=PASS",
                                     f"configuration=test_artifact_directory={directory}",
                                     f"configuration=scientific_csv_sha256={digest}",
                                     *[f"configuration=case_{c}=PASS" for c in FWE29_SOURCE_TABLES],
                                     "metric=protocol-only", *["artifact="+str(p) for p in paths]]))
        report = self.root/"native.json"
        def check(rows):
            report.write_text(json.dumps({"exit_code":0,"results":[
                {"id":"FWE29","status":"PASS","configuration":rows}]}))
            return native_layout(report,2,"FWE29",FWE29_TABLES)
        self.assertEqual(check(configs)[0],check(configs)[1])
        with self.assertRaisesRegex(ValueError, "duplicated or nonpassing"):
            check([configs[0], configs[1].replace("case_P1=PASS", "case_L1-S=PASS")])
        # Rank 1 must not report rank 0's files, even if the CSVs and their
        # content hashes are identical on a successful replicated run.
        with self.assertRaisesRegex(ValueError, "wrong rank-1"):
            check([configs[0], configs[1].replace(str(ranks[1]), str(ranks[0]))])
        next(ranks[1].glob("*.csv")).write_text("CORRUPT SOFTWARE RECORD")
        with self.assertRaisesRegex(ValueError, "differ from native digest"):
            check(configs)


if __name__ == "__main__":
    unittest.main()
