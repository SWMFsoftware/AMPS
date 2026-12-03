#!/usr/bin/env python3
"""Stage-7 generated-source identity: only CheckMacro guard blocks are ignored.

run_stage7_checkpoint_tests.build_identity requires each generated
build/main checkpoint source to equal the checked-out srcSEP file. A default
AMPS build runs utility/CheckMacro.pl, which inserts guard blocks that can
only stop compilation; raw byte equality therefore failed on every
CheckMacro-on build (the nightly), so the Stage-7 campaign never started.

The independent reference is the real CheckMacro.pl run on copies of the five
checked-out files: removing only exact guard blocks must recover each file
byte for byte. The remaining cases are the defects the gate must still
detect: whitespace or code changes outside a block, code or a mismatched
macro inside the markers, a malformed block, and marker text in the
checked-out source. This is an infrastructure identity check; it qualifies
no checkpoint physics.
"""
import contextlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_stage7_checkpoint_tests as gate  # noqa: E402

FILES = ('main.cpp', 'physics_checkpoint.cpp', 'physics_checkpoint.h',
         'util/sep_checkpoint_native_validation.cpp', 'util/sep_checkpoint_native_validation.h')
CHECKMACRO = gate.REPO / 'utility/CheckMacro.pl'


def block(macros, indent=b'', newline=b'\n'):
    """The exact text utility/CheckMacro.pl generate_check_block emits."""
    out = indent + b'/* AMPS_CHECKMACRO_BEGIN */' + newline
    for macro in macros:
        out += indent + b'#ifndef ' + macro + newline
        out += indent + b'#error "AMPS: ' + macro + b' is used in a preprocessor expression but is not defined"' + newline
        out += indent + b'#endif' + newline
    return out + indent + b'/* AMPS_CHECKMACRO_END */' + newline


SOURCE = b'int a;\n#if _A_ == _ON_\nint b;\n  #if _B_\n  int c;\n  #endif\n#endif\n'
GENERATED = (b'int a;\n' + block([b'_A_', b'_ON_']) + b'#if _A_ == _ON_\nint b;\n' +
             block([b'_B_'], b'  ') + b'  #if _B_\n  int c;\n  #endif\n#endif\n')


class GeneratedSourceIdentity(unittest.TestCase):
    @unittest.skipUnless(shutil.which('perl') and CHECKMACRO.is_file(), 'perl or utility/CheckMacro.pl unavailable')
    def test_real_checkmacro_output_recovers_each_checked_out_file(self):
        with tempfile.TemporaryDirectory() as work:
            tree = Path(work) / 'main'
            for name in FILES:
                (tree / name).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(gate.REPO / 'srcSEP' / name, tree / name)
            run = subprocess.run(['perl', str(CHECKMACRO), str(tree), '--in-place'],
                                 capture_output=True, text=True, timeout=120)
            self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
            inserted = 0
            for name in FILES:
                original = (gate.REPO / 'srcSEP' / name).read_bytes()
                generated = (tree / name).read_bytes()
                inserted += len(gate.CHECKMACRO_GUARD_BLOCK.findall(generated))
                self.assertEqual(gate.without_checkmacro_guards(generated), original, name)
            # The case that blocked the nightly must actually be exercised.
            self.assertGreater(inserted, 0, 'CheckMacro inserted no guard block; the control is vacuous')

    def test_indented_multi_macro_and_crlf_blocks_are_removed_exactly(self):
        self.assertEqual(gate.without_checkmacro_guards(GENERATED), SOURCE)
        crlf_source = SOURCE.replace(b'\n', b'\r\n')
        crlf_generated = (b'int a;\r\n' + block([b'_A_', b'_ON_'], newline=b'\r\n') +
                          b'#if _A_ == _ON_\r\nint b;\r\n' + block([b'_B_'], b'  ', b'\r\n') +
                          b'  #if _B_\r\n  int c;\r\n  #endif\r\n#endif\r\n')
        self.assertEqual(gate.without_checkmacro_guards(crlf_generated), crlf_source)

    def test_whitespace_or_code_change_outside_a_block_is_still_a_mismatch(self):
        # No whitespace normalization: a changed indent or spacing must fail.
        for changed in (GENERATED.replace(b'int b;', b'int  b;'), GENERATED.replace(b'  int c;', b'\tint c;'),
                        GENERATED.replace(b'int b;', b'int b = 1;')):
            self.assertNotEqual(gate.without_checkmacro_guards(changed), SOURCE)

    def test_code_or_mismatched_macro_inside_markers_is_refused(self):
        bad_blocks = [
            # code placed between the markers
            block([b'_A_']).replace(b'#endif\n', b'#endif\n#define _A_ 1\n'),
            # #error names a different macro than its #ifndef
            block([b'_A_']).replace(b'"AMPS: _A_', b'"AMPS: _B_'),
            # mixed indentation inside one block
            block([b'_A_'], b'  ').replace(b'  #endif', b'#endif'),
            # empty block (the generator never emits one)
            b'/* AMPS_CHECKMACRO_BEGIN */\n/* AMPS_CHECKMACRO_END */\n',
            # unterminated block
            b'/* AMPS_CHECKMACRO_BEGIN */\n#ifndef _A_\n',
        ]
        for bad in bad_blocks:
            with self.assertRaises(ValueError):
                gate.without_checkmacro_guards(b'int a;\n' + bad + b'int b;\n')

    def test_build_identity_rejects_marker_text_in_checked_out_source(self):
        # Exercise the real build_identity on a minimal fake checkout/build pair.
        with tempfile.TemporaryDirectory() as work:
            repo, build = Path(work) / 'repo', Path(work) / 'build'
            for name in FILES:
                for path in (repo / 'srcSEP' / name, build / 'build/main' / name):
                    path.parent.mkdir(parents=True, exist_ok=True)
                (repo / 'srcSEP' / name).write_bytes(SOURCE)
                (build / 'build/main' / name).write_bytes(GENERATED)
            for path in ('amps', 'build/libAMPS.a', 'build/main/main.a', 'Makefile.conf', 'Makefile.def',
                         'Makefile.local', 'build/pic/picGlobal.dfn'):
                (build / path).parent.mkdir(parents=True, exist_ok=True)
                (build / path).write_bytes(b'')
            saved = gate.REPO, gate.pic_dependency_closure
            try:
                gate.REPO, gate.pic_dependency_closure = repo, (lambda _build: [])
                self.assertIn(str(build / 'build/main/physics_checkpoint.cpp'), gate.build_identity(build))
                (repo / 'srcSEP/physics_checkpoint.cpp').write_bytes(GENERATED)   # markers in the checkout
                with self.assertRaisesRegex(ValueError, 'checked-out source contains CheckMacro marker text'):
                    gate.build_identity(build)
                (repo / 'srcSEP/physics_checkpoint.cpp').write_bytes(SOURCE.replace(b'int a;', b'int z;'))
                with self.assertRaisesRegex(ValueError, 'generated checkpoint source differs'):
                    gate.build_identity(build)
            finally:
                gate.REPO, gate.pic_dependency_closure = saved


if __name__ == '__main__':
    unittest.main(verbosity=2)
