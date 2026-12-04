"""Fail closed on missing/duplicate audit outputs and unapproved axioms."""
import pathlib
import re
import sys

names = re.findall(r'^#print axioms (\S+)$', pathlib.Path('Audit.lean').read_text(), re.M)
assert len(names) == len(set(names)) == 9
expected = {"BranchingProgramCore." + name for name in (
    "pow_half_ge_one_sub_half_mul", "product_survival_overlap_bound",
    "hardcore_edge_rectangle_bound", "falling_factorial_ratio_ge",
    "zero_skipping_syntactic_quota", "splice_inter_le_heavy",
    "anchor_cross_probe_bound", "adaptive_3block_beats_48_percent",
    "lps_53_ramanujan_bound",
)}
if set(names) != expected:
    raise SystemExit("Unexpected audit manifest contents")
allowed = {'propext', 'Classical.choice', 'Quot.sound'}
seen = set()
for m in re.finditer(r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",
                     pathlib.Path(sys.argv[1]).read_text(), re.DOTALL):
    name, deps = m.groups()
    if name not in expected or name in seen:
        raise SystemExit(f'Unexpected or duplicate audit: {name}')
    seen.add(name)
    actual = {s.strip() for s in (deps or '').split(',') if s.strip()}
    if not actual <= allowed:
        raise SystemExit(f'Unapproved axioms in {name}: {actual - allowed}')
if seen != expected:
    raise SystemExit(f'Missing audits: {expected - seen}')
print(f'All {len(seen)} named theorem axiom audits passed.')
