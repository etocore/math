"""Check the local index, or reproduce it from both snapshots. Python 3.10+, offline."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import re

INDEX = Path(__file__).with_name("targets.tsv")
HEADER = ("id", "topic", "statement", "line", "project", "module", "entry", "goal",
          "entry_line", "statement_sha256", "module_sha256")
# A reading order based on the announcement. The absolute-shtuki slot is empty.
GROUPS = {
    1: [1, 2, 3, 33, 34],
    2: [15, 16, 18],
    3: [11, 12, 13, 14, 17, 26, 29, 30, 37, 38],
    4: [6, 7, 8, 36, 39],
    5: [40, 41],
    6: [],
    7: [4, 10, 20],
    8: [5, 9, 19, 21, 22, 23, 24, 25, 27, 28, 31, 32, 35],
}
TOPIC = {n: t for t, group in GROUPS.items() for n in group}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def inventory(rows):
    names = sorted({r["statement"] for r in rows})
    projects = {r["project"] for r in rows}
    copies = {(r["statement"], r["project"]) for r in rows}
    modules = {(r["module"], r["project"]) for r in rows}
    require(len(names) == 41 and len(copies) == 53, "file inventory changed")
    require(len(rows) == len(modules) == 56 and len(projects) == 15, "target inventory changed")
    for r in rows:
        n = names.index(r["statement"]) + 1
        require((int(r["id"]), int(r["topic"])) == (n, TOPIC[n]), r["statement"])
        require(r["module"].startswith(r["statement"] + "Proved"), r["module"])
        require(r["goal"].startswith(r["statement"] + "."), r["goal"])
        for name in ("statement_sha256", "module_sha256"):
            require(re.fullmatch("[a-f0-9]{64}", r[name]), r[name])
    print("41 statements, 53 project copies, 56 proof modules, 15 projects")


def reconstruct(statements, release):
    originals = sorted(statements.glob("*.lean"))
    by_name = {f.stem: i for i, f in enumerate(originals, 1)}
    copies = {f for f in release.glob("project-*/src/Statements/*.lean") if f.stem in by_name}
    used = set()
    rows = []
    for proof in sorted(release.glob("project-*/src/Statements/*Proved*.lean")):
        key = proof.stem.split("Proved")[0]
        n = by_name[key]
        original = (statements / (key + ".lean")).read_bytes()
        copy = proof.with_name(key + ".lean")
        used.add(copy)
        # Delete the admitted declaration and a blank line in the original mirror.
        stub = b"theorem statement : Statement := sorry\n\n"
        require(original.count(stub) == 1, key + " unexpected challenge format")
        stripped = original.replace(stub, b"")
        if key == "LangSilvermanConjecture":
            stripped = stripped.replace(b"open Classical in\n\ndef sectionValue",
                                        b"open Classical in\ndef sectionValue")
        require(stripped == copy.read_bytes(), f"changed definitions in {copy}")
        sl = next(i for i, s in enumerate(original.splitlines(), 1) if s.startswith(b"def Statement "))
        data = proof.read_bytes()
        entries, prefix = [], ""
        for i, s in enumerate(data.decode().splitlines(), 1):
            if s.startswith("namespace "):
                prefix = s.split()[1] + "."
            m = re.match(r"^theorem ((?:w\d+\.)?(?:w765667|w897157)) : (.+?) :=", s)
            if m:
                entries.append((prefix + m[1], m[2], i))
        require(len(entries) == 1, str(proof))
        row = (n, TOPIC[n], key, sl, proof.parents[2].name, proof.stem,
               *entries[0], digest(original), digest(data))
        rows.append(row)
    require(used == copies, "a project copy is missing from the index")
    stream = io.StringIO()
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(sorted(rows))
    return stream.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--statements", type=Path, help="December 7 Statements directory")
    parser.add_argument("--release", type=Path, help="December 12 Arithmetic directory")
    args = parser.parse_args()
    if bool(args.statements) != bool(args.release):
        parser.error("supply both directories together")
    raw = INDEX.read_text(encoding="utf-8")
    inventory(list(csv.DictReader(io.StringIO(raw), delimiter="\t")))
    if args.statements:
        require(raw == reconstruct(args.statements, args.release), "source mismatch")
        print("Reproduced the complete index from the two snapshots.")
    else:
        print("Index structure only. Pass both source directories to check the files.")


if __name__ == "__main__":
    main()
