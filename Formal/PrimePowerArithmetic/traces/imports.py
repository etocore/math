"""Map source imports. This deliberately records weaker evidence than a proof-term trace."""
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
SAMPLE = ("M64375", "M82827", "M17294", "M64137", "M32461",
          "M21843", "M53721", "M38715", "M27339")
IMPORT = re.compile(rb"^(?:public\s+)?import\s+P\.(M\d{5})\s*$", re.M)


def analyze(directory):
    cache = {}
    def read(root, name):
        path = root / (name + ".lean")
        if path not in cache:
            data = path.read_bytes()
            cache[path] = ([m.decode() for m in IMPORT.findall(data)], hashlib.sha256(data).hexdigest())
        return cache[path]

    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(["project", "wrapper", "reachable_P", *SAMPLE])
    common = names = None
    with (HERE.parent / "sources" / "targets.tsv").open(encoding="utf8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            root = directory / row["project"] / "src"
            initial, digest = read(root / "Statements", row["module"])
            if digest != row["module_sha256"]:
                raise ValueError("wrapper digest mismatch")
            stack = list(initial)
            seen = {}
            while stack:
                current = stack.pop()
                if current in seen:
                    continue
                children, seen[current] = read(root / "P", current)
                stack.extend(children)
            pairs = set(seen.items())
            names = set(seen) if names is None else names & set(seen)
            common = pairs if common is None else common & pairs
            writer.writerow([row["project"], row["module"], len(seen),
                             *(seen.get(m, "-") for m in SAMPLE)])
    summary = {"common_by_name":len(names), "common_byte_identical":len(common)}
    projects = sorted(directory.glob("project-*/src/P"))
    if len(projects) != 15 or not set(SAMPLE) <= names:
        raise ValueError("Unexpected release contents")
    matching = {}
    for m in sorted(names):
        data = {hashlib.sha256(b" ".join((root / (m + ".lean")).read_bytes().split())).hexdigest()
                for root in projects}
        if len(data) == 1:
            matching[m] = data.pop()
    summary["common_after_whitespace_collapse"] = len(matching)
    summary["sample_after_whitespace_collapse"] = {k:matching.get(k) for k in SAMPLE}
    summary["normalized_shared_map_sha256"] = hashlib.sha256(json.dumps(matching,sort_keys=True).encode()).hexdigest()
    report = HERE / "shared.json"
    if report.exists() and json.loads(report.read_text()) != summary:
        raise ValueError("Shared module digest mismatch")
    if not report.exists():
        report.write_text(json.dumps(summary,indent=2) + "\n")
    print(len(names), "common by name,", len(matching), "after whitespace collapse")
    print(len(common), "identical (P module name, file hash) pairs common to every import graph")
    for m in SAMPLE:
        print(m, "common" if any(x == m for x, digest in common) else "varies")
    return out.getvalue()


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Pass the path of the extracted Arithmetic directory")
    generated = analyze(Path(sys.argv[1]))
    index = HERE / "imports.tsv"
    if not index.exists():
        index.write_text(generated, encoding="utf8")
    elif index.read_text(encoding="utf8") != generated:
        raise ValueError("Import index differs")
    else:
        print("Import index reproduced")
