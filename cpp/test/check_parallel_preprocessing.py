#!/usr/bin/env python3
"""Check bounded preprocessing against the unchanged Python + ASTRAL pipeline."""
import argparse
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from arb_resolve_polytomies import resolve_file


def call(command, log):
    start = time.monotonic()
    with log.open("w") as out:
        subprocess.run(list(map(str, command)), cwd=ROOT, stdout=out,
                       stderr=subprocess.STDOUT, check=True)
    return time.monotonic() - start


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--input", type=Path, action="append", default=[])
    p.add_argument("--native", type=Path, default=ROOT / "cpp/bin/stelar-pro-cpp-cpu")
    p.add_argument("--workers", type=int, nargs="+", default=[1, 4, 8, 28, 32])
    p.add_argument("--modes", nargs="+", choices=("s2", "s3"), default=["s2", "s3"])
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rng = random.Random(49103)
    examples = ["[&R] ((a:1,b:2,c:3)X:4,(a:5,d:6):7,e:8);",
                "('a':.1,b:2e-4,c:3,d:1,e:2,f:3,g:4);",
                "((a,a),(a,b));", "((g,h),(i,j));", "(x,y);"]
    for _ in range(400):
        nodes = [f"{rng.randrange(24)}:{rng.random():.9f}" for _ in range(rng.randrange(4, 75))]
        while len(nodes) > 1:
            k = rng.randrange(2, min(8, len(nodes)) + 1)
            selected = rng.sample(range(len(nodes)), k)
            node = "(" + ",".join(nodes[i] for i in selected) + f"):{rng.random():.9f}"
            nodes = [node for i, node in enumerate(nodes) if i not in selected] + [node]
        examples.append(nodes[0] + ";")
    fixture = args.output / "fixtures.trees"
    fixture.write_text("\n".join(examples) + "\n")
    rows = []
    for number, source in enumerate([fixture, *args.input]):
        folder = args.output / str(number)
        folder.mkdir(exist_ok=True)
        original = folder / "python.resolved"
        resolve_file(source, original)
        elapsed = call([ROOT / "ASTER-Linux/bin/astral-pro3", "-T", "-o",
                       folder / "astral.tagged", original], folder / "astral.log")
        call([ROOT / "cpp/build/test_preprocessing", source, folder / "native.resolved",
              folder / "native.tagged"], folder / "native.log")
        assert original.read_bytes() == (folder / "native.resolved").read_bytes(), source
        assert (folder / "astral.tagged").read_bytes() == (folder / "native.tagged").read_bytes(), source
        # --verify-parse is before candidate construction/NNI, isolating preprocessing.
        for mode in args.modes:
            reference = folder / f"parsed.{mode}.reference"
            call([args.native, "-i", folder / "astral.tagged", "-o", reference,
                  "--search-space", mode, "--tagged-input", "--verify-parse", "--cpu"],
                 folder / f"parsed.{mode}.reference.log")
            for workers in args.workers:
                output = folder / f"parsed.{mode}.{workers}"
                call([args.native, "-i", source, "-o", output, "--search-space", mode,
                      "--threads", workers, "--verify-parse", "--cpu"],
                     folder / f"parallel.{mode}.{workers}.log")
                assert reference.read_bytes() == output.read_bytes(), (source, mode, workers)
        rows.append(dict(input=str(source), status="PASS", input_sha256=digest(source),
                         tagged_sha256=digest(folder / "native.tagged"),
                         astral_seconds=elapsed, workers=args.workers, modes=args.modes))
        (args.output / "results.json").write_text(json.dumps(rows, indent=2) + "\n")
        print("PASS", source, "resolved/tagged bytes and", args.modes, args.workers,
              "worker parsed trees", flush=True)


if __name__ == "__main__":
    main()
