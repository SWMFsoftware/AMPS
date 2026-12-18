#!/usr/bin/env python3
"""Offline integrity checks for the AMPS surface tagging tool."""

import hashlib
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from tag_nastran_materials import read_mapping, tag_mesh, write_tagged
from goce_phase2_integration import prepare


class TagMaterials(unittest.TestCase):
    def setUp(self):
        # Use the archived GOCE bytes to check columns independently of
        # the transformation. The groups below are numerical fixtures only.
        self.source = Path(__file__).resolve().parents[2] / "input/goce-flight/goce.bdf"
        self.data = self.source.read_bytes()
        self.digest = hashlib.sha256(self.data).hexdigest()
        self.tags = {eid: (17 if eid % 2 else 83) for eid in range(300, 0, -1)}

    def test_only_pid_columns_change(self):
        tagged = tag_mesh(self.data, self.tags)
        self.assertEqual(len(self.data), len(tagged))
        for old, new in zip(self.data.splitlines(True), tagged.splitlines(True)):
            if old.startswith(b"CTRIA3 "):
                eid = int(old.split()[1])
                self.assertEqual(new[:16] + new[24:], old[:16] + old[24:])
                self.assertEqual(int(new.split()[2]), self.tags[eid])
            else:
                self.assertEqual(new, old)
        self.assertEqual(tag_mesh(tagged, self.tags, [17, 83]), tagged)

    def test_file_integrity(self):
        with TemporaryDirectory() as directory:
            mapping = Path(directory) / "table.csv"
            output = Path(directory) / "tagged.bdf"
            mapping.write_text("element_id,attribute_id\n" +
                               "".join(f"{k},{v}\n" for k, v in self.tags.items()))
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                write_tagged(self.source, mapping, output, "0"*64)
            self.assertFalse(output.exists())
            receipt = write_tagged(self.source, mapping, output, self.digest)
            self.assertEqual(receipt["mesh_sha256"], hashlib.sha256(output.read_bytes()).hexdigest())
            self.assertEqual(receipt["facet_counts_by_attribute"], {17: 150, 83: 150})
            with self.assertRaises(FileExistsError):
                write_tagged(self.source, mapping, output, self.digest)
            self.assertEqual(self.source.read_bytes(), self.data)

    def test_example_replays_the_linked_control(self):
        # Keep the standalone example tied to the same geometry, inflow,
        # species and two-material assignment used by the MPI regression.
        examples = self.source.parents[1] / "test"
        with TemporaryDirectory() as directory:
            cases = Path(directory) / "cases"
            prepare(cases)
            for extension, generated in (("csv", "control-maps/mixed.csv"), ("in", "mixed/phase2.in")):
                fixture = examples / ("goce-material-control." + extension)
                self.assertEqual(fixture.read_bytes(), (cases / generated).read_bytes())

    def test_exact_coverage(self):
        incomplete = self.tags.copy()
        del incomplete[5]
        with self.assertRaisesRegex(ValueError, "No assignment"):
            tag_mesh(self.data, incomplete)
        with self.assertRaisesRegex(ValueError, "absent"):
            tag_mesh(self.data, {**self.tags, 301: 17})
        duplicate = self.data.replace(b"CTRIA3  2       ", b"CTRIA3  1       ", 1)
        with self.assertRaisesRegex(ValueError, "Duplicate mesh"):
            tag_mesh(duplicate, self.tags)

    def test_invalid_maps(self):
        for rows in (b"1,17\n1,83", b"1,0", b"1,-2", b"1,17x", b"2,100000000", b"1,2,3"):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                read_mapping(b"element_id,attribute_id\n" + rows)

    def test_protect_injection_membership(self):
        for tag in (1, 83, 999):
            with self.subTest(tag=tag), self.assertRaisesRegex(ValueError, "injection group"):
                tag_mesh(self.data, self.tags, [tag])

    def test_native_reader_boundaries(self):
        # An eight-digit left-aligned PID adjacent to the next GRID ID
        # would become a single integer token in the native reader.
        with self.assertRaisesRegex(ValueError, "merge fields"):
            tag_mesh(self.data, {**self.tags, 1: 12345678})
        split = self.data.replace(b"CTRIA3  2       ", b"$ split\nCTRIA3  2       ", 1)
        with self.assertRaisesRegex(ValueError, "contiguous"):
            tag_mesh(split, self.tags)


if __name__ == "__main__":
    unittest.main()
