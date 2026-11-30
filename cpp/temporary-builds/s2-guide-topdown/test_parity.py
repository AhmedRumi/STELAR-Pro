#!/usr/bin/env python3
"""Full ordered scope-mask/completed-topology parity with the archived Java S4 variants."""
import argparse
import json
import pathlib
import random
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]
ARCHIVE = REPO.parent / "data/sim200_500/stelar-s4-scope-extended-first250-20261128"


def invoke(command, log):
    with log.open("w") as stream:
        subprocess.run([str(x) for x in command], check=True, cwd=REPO,
                       stdout=stream, stderr=subprocess.STDOUT)


def random_tree(rng, n):
    pool = [(str(x), {x}) for x in (rng.randrange(n) for _ in range(rng.randrange(8, 45)))]
    while len(pool) > 1:
        a, aa = pool.pop(rng.randrange(len(pool)))
        b, bb = pool.pop(rng.randrange(len(pool)))
        pool.append((f"({a},{b})" + ("D" if aa & bb else ""), aa | bb))
    return pool[0][0] + ";"


def full_tree(n):
    pool = [str(x) for x in range(n)]
    while len(pool) > 1:
        pool = [f"({pool[i]},{pool[i+1]})" if i+1 < len(pool) else pool[i]
                for i in range(0, len(pool), 2)]
    return pool[0] + ";"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=pathlib.Path, default=HERE / "validation")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    classes = out / "java-classes"
    classes.mkdir(exist_ok=True)
    cp = str(ARCHIVE / "classes") + ":" + str(REPO / "build")
    invoke(["javac", "-cp", cp, "-d", classes, HERE / "JavaScopeReference.java"], out/"javac.log")
    rng = random.Random(11302026)
    fixtures = {
        "archived-s4-scopes": (REPO / "cpp/test/fixtures/s4_scopes.trees").read_text(),
        "random12": "\n".join([full_tree(12)] + [random_tree(rng,12) for _ in range(180)])+"\n",
        "random70": "\n".join([full_tree(70)] + [random_tree(rng,70) for _ in range(80)])+"\n",
    }
    report = {}
    for name, text in fixtures.items():
        source=out/(name+".trees");source.write_text(text)
        native=out/(name+".cpp1.txt")
        invoke([HERE/"build/test_scopes",source,native,1],out/(name+".cpp1.log"))
        multi=out/(name+".cpp4.txt")
        invoke([HERE/"build/test_scopes",source,multi,4],out/(name+".cpp4.log"))
        assert native.read_text()==multi.read_text(),name+": C++ ordered thread parity"
        java=out/(name+".java.txt")
        invoke(["java","-cp",str(classes)+":"+cp,"JavaScopeReference",source,java,4],
               out/(name+".java.log"))
        cpp=[line for line in native.read_text().splitlines() if not line.startswith("Q ")]
        jvm=java.read_text().splitlines()
        assert cpp==jvm, name+": full Java/C++ missing masks or completed trees differ"
        report[name]={"families":text.count(";"),"ordered_scope_and_topology_lines":len(cpp),
                      "cpp_1_4_threads":"exact","java_parity":"exact"}
    (out/"scope-parity.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
