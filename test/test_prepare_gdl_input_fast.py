#!/usr/bin/env python3
"""scripts/prepare_gdl_input_fast (C) against scripts/prepare_gdl_input.py.

1. The GDL normalization tests of test_gdl_input.py, run with the C binary.
2. Byte comparison with the Python script on hand-written edge cases and on randomly
   mutated trees: exit code, stdout, stderr and, on success, the normalized trees and the
   metadata JSON must be identical. Exit code 3 of the binary (input it leaves to Python,
   e.g. non-ASCII) is accepted.
The binary is built with scripts/build_prepare_gdl_input_fast.sh when missing or older
than its source. PREP_FAST_FUZZ sets the number of random cases (default 400).
"""
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts/prepare_gdl_input.py"
SOURCE = ROOT / "scripts/prepare_gdl_input_fast.c"
BINARY = ROOT / "scripts/bin/prepare_gdl_input_fast"
sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_gdl_input as base  # noqa: E402  (module import: its own TestCase is not collected here)


def setUpModule():
    if not BINARY.exists() or BINARY.stat().st_mtime < SOURCE.stat().st_mtime:
        subprocess.run(["bash", str(ROOT / "scripts/build_prepare_gdl_input_fast.sh")], check=True,
                       capture_output=True)


class FastGDLInputTests(base.GDLInputTests):
    """The Python script's tests, with the C binary in its place."""

    def prepare(self, work, text, expected=2, reference="((0,1),(2,3));\n"):
        source = work / "all_gt.trees"
        source.write_text(text)
        truth = work / "s_tree.trees"
        truth.write_text(reference)
        result = subprocess.run([
            str(BINARY), "--input", str(source), "--reference", str(truth),
            "--output", str(work / "normalized.trees"),
            "--metadata", str(work / "metadata.json"), "--expected-genes", str(expected),
        ], capture_output=True, text=True)
        self.assertEqual(source.read_text(), text)
        return result


REF = b"((((1:1,2:1):1,3:2):1,(4:1,5:1):2):1,(6:3,7:3):1);\n"
G = b"(((1_0_0:1,2_0_0:1):1,3_0_0:2):1,((4_0_0:1,5_0_0:1):1,(6_0_0:1,7_0_0:1):1):1);\n"
HAND = {
    "plain": (G * 3, REF), "already_species": (b"((1,2),(3,4));\n" * 2, REF),
    "mixed": (b"((1,2_3_4),(3_0_1,4));\n", REF), "dup_copies": (b"((1_0_0,1_0_1),(1_0_2,(2_0_0,2_0_1)));\n", REF),
    "no_trailing_newline": (G.rstrip(b"\n"), REF), "crlf": (G.replace(b"\n", b"\r\n") * 2, REF),
    "cr_only": (G.replace(b"\n", b"\r") * 2, REF), "multiline_tree": (b"((1_0_0:1,\n2_0_0:1)\n:1,\r\n3_0_0);\n", REF),
    "two_per_line": (b"((1,2),3);((4,5),6);\n", REF), "leading_ws": (b"\n\n  \t((1,2),3);\n \x0b\x0c((4,5),6);\n", REF),
    "trailing_ws": (G + b"  \n\t\n", REF), "trailing_garbage": (G + b"x", REF), "trailing_open": (G + b"((1,2)", REF),
    "unbalanced_close": (b"((1,2)),3);\n", REF), "unclosed_at_semicolon": (b"((1,2),3;\n", REF),
    "empty_file": (b"", REF), "ws_file": (b"\n \n", REF), "only_semicolons": (b";\n;\n", REF), "no_leaves": (b"();\n", REF),
    "unmappable": (b"((1,2),x_0_0);\n", REF), "unmappable_later": (G + b"((1,2),99_0_0);\n", REF),
    "leading_zero": (b"((01_0_0,2),3);\n", REF), "two_parts": (b"((1_0,2),3);\n", REF), "four_parts": (b"((1_0_0_0,2),3);\n", REF),
    "internal_labels": (b"((1_0_0,2_0_0)foo:1,(3_0_0,4_0_0)'bar':2)root;\n", REF),
    "quoted_leaves": (b"(('1_0_0','2'),('3_0_1',4));\n", REF), "quoted_with_quote": (b"(('1_0_0','it''s'),3);\n", REF),
    "comments": (b"((1_0_0[&a=1],2_0_0:1[c;d]),[x(y]3_0_0);\n", REF), "nested_comments": (b"((1_0_0[a[b;]c],2),3);\n", REF),
    "semicolon_in_quote": (b"(('1;x',2),3);\n", REF), "unterminated_quote": (b"(('1_0_0,2),3);\n", REF),
    "unterminated_comment": (b"((1_0_0[abc,2),3);\n", REF), "stray_close_bracket": (b"((1_0_0],2),3);\n", REF),
    "colon_first": (b"((:1,2),3);\n", REF), "space_in_label": (b"((1_0_0 x,2),3);\n", REF), "vt_in_label": (b"((1_0\x0b0,2),3);\n", REF),
    "fs_chars": (b"\x1c((1,2),3);\x1f\n", REF), "nonascii": (b"((1,2),\xc3\xa9);\n", REF),
    "label_q_species": (b"(('1',2),3);\n", b"(('1':1,2:1):1,3:1);\n"),
    "ref_quoted_species": (b"(('a b_0_0',x),y);\n", b"(('a b':1,x:1):1,y:1);\n"),
    "ref_dup": (G, b"((1,1),2);\n"), "ref_empty": (G, b"  \n"), "ref_bad": (G, b"((1,2),3;\n"),
    "ref_one_child": (G, b"((1),2);\n"), "ref_trailing": (G, b"((1,2),3);x\n"), "ref_comment": (G, b"[c]((1,2)[d],3[e]:1[f]);\n"),
    "ref_nonnumeric": (b"((a_0_0,b),(c_1_1,d));\n", b"((a,b),(c,d));\n"),
    "ref_mixed_labels": (b"((a,1_0_0),(10_3_1,b));\n", b"((a,1),(10,b));\n"),
    "ref_bigint": (b"((123456789012_0_0,2),3);\n", b"((123456789012,2),3);\n"),
    "ref_label_backslash": (b"(('a\\b',x),y);\n", b"(('a\\b':1,x:1):1,y:1);\n"),
    "ref_label_dq": (b"((x,y),z);\n", b"(('a\"b':1,x:1):1,(y:1,z:1):1);\n"),
    "missing_species": (b"((1,2),3);\n", REF), "empty_label": (b"((,2),3);\n", REF),
}


class ByteIdentityTests(unittest.TestCase):
    def compare(self, name, gene, reference, expected=None, env=None):
        with tempfile.TemporaryDirectory() as directory:
            d = Path(directory)
            (d / "in.trees").write_bytes(gene)
            (d / "ref.trees").write_bytes(reference)
            common = ["--input", str(d / "in.trees"), "--reference", str(d / "ref.trees")]
            if expected is not None:
                common += ["--expected-genes", str(expected)]
            py = subprocess.run([sys.executable, str(SCRIPT)] + common + [
                "--output", str(d / "py.out"), "--metadata", str(d / "py.json")], capture_output=True)
            c = subprocess.run([str(BINARY)] + common + [
                "--output", str(d / "c.out"), "--metadata", str(d / "c.json")], capture_output=True,
                env=dict(os.environ, **(env or {})))
            if c.returncode == 3:
                return "declined"
            self.assertEqual((py.returncode, py.stdout, py.stderr), (c.returncode, c.stdout, c.stderr), name)
            if py.returncode == 0:
                self.assertEqual((d / "py.out").read_bytes(), (d / "c.out").read_bytes(), name)
                self.assertEqual((d / "py.json").read_bytes(), (d / "c.json").read_bytes(), name)
            return py.returncode

    def test_hand_cases(self):
        for name, (gene, reference) in HAND.items():
            with self.subTest(name):
                self.compare(name, gene, reference)
        self.compare("expected_mismatch", G * 2, REF, expected=5)

    def test_portable_sha256(self):
        for name in ("plain", "crlf", "comments", "quoted_leaves"):
            gene, reference = HAND[name]
            self.compare(name, gene * 50, reference, env={"PREP_FAST_NO_SHANI": "1"})

    def test_random_mutations(self):
        rng = random.Random(2026)
        alphabet = list(b"(),;:[]' \t\n\r\x0b\x0c_0123456789abx\x1c") + [ord("1"), ord("_"), ord("0")] * 4
        bases = [G * 4, b"((1_0_0:0.1,1_0_1:0.2):0.3,(2_0_0:1,(3_0_0:1,4_0_0:1):1):1);\n" * 3,
                 b"(('1_0_0',2_0_0)[c],3_0_0);\n((4_0_0,5_0_0),6_0_0);\n"]

        def mutate(data):
            data = bytearray(data)
            for _ in range(rng.choice([1, 1, 1, 2, 3, 5])):
                pos = rng.randrange(len(data) + 1) if data else 0
                op = rng.random()
                if op < 0.4 and data:
                    data[min(pos, len(data) - 1)] = rng.choice(alphabet)
                elif op < 0.7:
                    data[pos:pos] = bytes([rng.choice(alphabet)])
                elif data:
                    del data[min(pos, len(data) - 1)]
            return bytes(data)

        for i in range(int(os.environ.get("PREP_FAST_FUZZ", "400"))):
            gene = mutate(rng.choice(bases))
            reference = mutate(REF) if rng.random() < 0.1 else REF
            with self.subTest(case=i):
                self.compare(f"random {i}", gene, reference, expected=rng.choice([None, None, 3, 4]))


if __name__ == "__main__":
    unittest.main()
