"""Reconstruct offsets, check ideal masks, decode arithmetic and correct residues."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
import json
from math import prod
from pathlib import Path

from check_distance_frame import N, TAGS, ray, moment_score

ROOT = Path(__file__).resolve().parent
SPEC = json.loads((ROOT / "phase_geometry.json").read_text())
DATA = json.loads((ROOT / "prime_replay.json").read_text())
P = tuple(SPEC["prime_vessels"])
LIMIT = 104*104+104


def design():
    # Rounded target angles in thousandths of a turn, before changing sign.
    targets = [0, 0, 216, 293, 342, 388, 425, 433] + [497]*5
    grid = SPEC["denominator"]
    angles, used = [], set()
    for t in targets:
        center = round(F(grid*t, 1000))
        for i in range(grid):
            delta = ((i+1)//2) * (-1)**i
            y = (center+delta) % grid
            added = {(y-x) % grid for x in angles} | {(x-y) % grid for x in angles}
            if y not in angles and len(added) == 2*len(angles) and added.isdisjoint(used):
                angles.append(y)
                used.update(added)
                break
        else:
            raise AssertionError("exhausted grid")
    assert angles == SPEC["forward_angles"] and N % grid == 0
    return [(-x*(N//grid)) % N for x in angles]


def template(obs, tags):
    # Exact cyclic matching after removing the payload. No ray IDs required.
    votes = Counter((s, (x-s*t) % N) for x in set(obs) for s in (-1, 1) for t in tags)
    (winner, count), (_, second) = votes.most_common(2)
    return winner if count > second else None


def masks(tags, new):
    sums = sorted((a+b) % N for a,b in combinations_with_replacement(tags, 2))
    spacing = min(b-a for a,b in zip(sums, sums[1:]+[sums[0]+N]))
    assert spacing == (64 if new else 2)
    pts = list(map(ray, tags))
    # Same Taylor and rounding enclosure as check_distance_frame.py.
    tol, dead = F(1,10**10), F(1,1000)
    counts = []
    for lost in range(9):
        values = [-moment_score(sub) for sub in combinations(pts, 13-lost)]
        assert all(abs(abs(x)-dead)>tol for x in values)
        counts.append(sum(x>dead for x in values))
        if lost == (7 if new else 2):
            assert min(values)-tol > (F(5,1000) if new else F(3,1000))
        if lost == (8 if new else 3):
            assert min(values)+tol < -dead
    assert counts == ([1,13,78,286,715,1287,1716,1716,1189] if new else
                      [1,13,78,249,608,995,1217,1136,790])
    # Every exact 3-ray subset under two unknown shifted orientations.
    for s,shift in [(1,917),(-1,12013)]:
        obs = [(s*x+shift)%N for x in tags]
        for tri in combinations(obs, 3):
            assert template(tri, tags) == (s,shift)
        for errors in range(6):
            for missing in range(11-2*errors):
                corrupt = obs[missing+errors:] + [(shift-x*s+71)%N for x in tags[:errors]]
                assert template(corrupt, tags) == (s,shift)
    print("designed" if new else "original", "correct masks losing 0..8:", counts)


def paths(arm):
    out = []
    for row in DATA["rings"]:
        p = row["p"]
        rec = row[arm]
        assert rec["roundTrips"] == 13*row["frames"] == 13*4500*p
        assert rec["scores"][0]["correct"] == row["frames"]
        if arm == "designed":
            assert rec["lost7"]["correct"] == row["frames"]
            assert rec["maxRayError"] < 0.0008
        path = [0]
        for _ in range(p-1):
            path.append(rec["edges"][path[-1]])
        assert len(set(path)) == p and rec["edges"][path[-1]] == 0
        assert path == [(-j)%p for j in range(p)]
        if p != 12:
            out.append(path)
    assert [len(path) for path in out] == list(P)
    return out


def arithmetic(cycles):
    # Sectors are IDs, ranks are positions along the recovered cycle from zero.
    labels = [[path.index(x) for x in range(len(path))] for path in cycles]
    def word(v):
        return tuple(path[v % len(path)] for path in cycles)
    reference = {word(i): i for i in range(LIMIT+1)}
    # For each fixed (a,b), encode every c; inverse table gives the bounded CRT lift.
    vals = [word(i) for i in range(105)]
    def combine(u,v,mul):
        return tuple(path[(ix[x]*ix[y] if mul else ix[x]+ix[y]) % len(path)]
                     for path,ix,x,y in zip(cycles,labels,u,v))
    sums = [ [[path[(ix[x]+ix[y]) % len(path)] for y in range(len(path))]
              for x in range(len(path))] for path,ix in zip(cycles,labels)]
    for a,u in enumerate(vals):
        for b,v in enumerate(vals):
            r = combine(u,v,True)
            assert reference[combine(u,v,False)] == a+b
            assert reference[r] == a*b
            add = [table[x] for table,x in zip(sums,r)]
            for c,w in enumerate(vals):
                mac = tuple(tab[y] for tab,y in zip(add,w))
                assert reference[mac] == a*b+c


def correct():
    # Omit each channel in turn and rejoin the six survivors.
    assert tuple(sorted(P)) == P and prod(P[:5]) > LIMIT
    checks = 0
    for i,p in enumerate(P):
        others = P[:i]+P[i+1:]
        m = prod(others)
        weights = [m//q * pow(m//q, -1, q) for q in others]
        assert all(m % q == 0 for q in others)
        for n in range(LIMIT+1):
            residues = tuple(n%q for q in P)
            lift = sum(a*b for a,b in zip(residues[:i]+residues[i+1:],weights)) % m
            assert lift == n
            for bad in range(p):
                if bad != residues[i]:
                    assert lift % p != bad
                    checks += 1
    assert checks == 742628
    # Now use the actual unknown-location decoder on every bad value.
    # A six-coordinate key maps to at most one message. Any two accepted
    # candidates agree at five primes, forcing the same bounded integer.
    punctured = [{} for _ in P]
    for n in range(LIMIT+1):
        r = tuple(n%q for q in P)
        for i in range(7):
            punctured[i][r[:i]+r[i+1:]] = n
    for n in range(LIMIT+1):
        r = tuple(n%q for q in P)
        for j,p in enumerate(P):
            for bad in range(p):
                if bad == r[j]:
                    continue
                z = r[:j]+(bad,)+r[j+1:]
                got = {d.get(z[:i]+z[i+1:]) for i,d in enumerate(punctured)}
                got.discard(None)
                assert got == {n}
    print("One bad residue corrected:", checks)


if __name__ == "__main__":
    masks(TAGS, False)
    new = design()
    assert [v*256 % 1 * N for v in DATA["offsets"]] == new
    masks(new, True)
    for arm in ("original","designed"):
        arithmetic(paths(arm))
    correct()
    print("Both arms passed 11025 pairs and 1157625 multiply-add triples each.")
