"""Exact endpoint model of the reversible prime-ring coupling. Standard library."""
from bisect import bisect_left
from math import prod
from pathlib import Path
import json

P = (3, 5, 7, 11, 13, 17, 19)
M = prod(P)
LIMIT = 10920
HALF = LIMIT // 2
W = tuple((M//p) * pow(M//p, -1, p) for p in P)
# Slot zero is home. Every other slot names one ring and a nonzero step.
ERRORS = [(0, 0)] + [(i, d) for i,p in enumerate(P) for d in range(1,p)]
OFFSETS = tuple(d*W[i] % M for i,d in ERRORS)
BANK = sorted(((o+HALF) % M, j) for j,o in enumerate(OFFSETS))
CENTERS = [x for x,_ in BANK]


def armed(y):
    # Binary search is a software shortcut for the bank on exact inputs.
    phi = sum(v*w for v,w in zip(y,W)) % M
    k = bisect_left(CENTERS, phi)
    for pos in (k-1, k % len(BANK)):
        center,j = BANK[pos]
        gap = abs(phi-center)
        if min(gap, M-gap) <= 7000:
            return j
    return 0


def swap_flag(flag, j):
    return j if flag == 0 else 0 if flag == j else flag


def forward(y, flag):
    j = swap_flag(flag, armed(y))
    # Two parallel banks of reflected labels. Their composition subtracts d.
    i,d = ERRORS[j]
    mid = tuple((-a) % p for a,p in zip(y,P))
    return tuple((-a-(d if k == i else 0)) % p
                 for k,(a,p) in enumerate(zip(mid,P))), j


def backward(x, j):
    i,d = ERRORS[j]
    y = list(x)
    y[i] = (y[i]+d) % P[i]
    y = tuple(y)
    return y, swap_flag(j,armed(y))


def word(x):
    return tuple(x % p for p in P)


def recorded_frames():
    # Actual sector IDs from the first clean readout of each earlier ring.
    report = json.loads(Path(__file__).with_name("prime_replay.json").read_text())
    for arm in ("original", "designed"):
        path = []
        for row in report["rings"]:
            if row["p"] == 12:
                continue
            edges = row[arm]["edges"]
            cycle = [0]
            for _ in range(row["p"]-1):
                cycle.append(edges[cycle[-1]])
            assert len(set(cycle)) == row["p"] and edges[cycle[-1]] == 0
            path.append(cycle)
        assert tuple(map(len, path)) == P
        for n in (0, 1, 105, HALF, LIMIT):
            clean = [c[n % len(c)] for c in path]
            for j,(i,d) in enumerate(ERRORS):
                observed = clean.copy()
                observed[i] = path[i][(n+d)%P[i]]
                y = tuple(c.index(v) for c,v in zip(path,observed))
                x,flag = forward(y,0)
                assert flag == j and [c[r] for c,r in zip(path,x)] == clean
                restored,home = backward(x,flag)
                assert home == 0 and [c[r] for c,r in zip(path,restored)] == observed


def main():
    recorded_frames()
    assert all(w % q == int(i==k) for i,w in enumerate(W) for k,q in enumerate(P))
    assert M == 4849845 and len(set(OFFSETS)) == len(ERRORS) == 69
    gaps = [b-a for a,b in zip(CENTERS,CENTERS[1:]+[CENTERS[0]+M])]
    assert min(gaps) == 15015
    trials = 0
    for x in range(LIMIT+1):
        code = word(x)
        for j,(i,d) in enumerate(ERRORS):
            y = list(code)
            y[i] = (y[i]+d) % P[i]
            y = tuple(y)
            z = forward(y,0)
            assert z == (code,j)
            assert backward(*z) == (y,0)
            trials += 1
    # The inverse also works outside the promise, including nonblank memory.
    for j in range(69):
        for v in (1, 78911, M-1):
            assert backward(*forward(word(v),j)) == (word(v),j)
    # Two faults can imitate one. 0 and 1155 differ on only three rings.
    bad = (0,0,0,0,0,16,15)
    assert forward(bad,0)[0] == word(1155)
    assert backward(*forward(bad,0)) == (bad,0)
    # At the first length-15016 interval even one error can be ambiguous.
    alias = (0,0,0,0,0,0,15015 % 19)
    for x in (0,15015):
        assert sum(a != b for a,b in zip(alias,word(x))) == 1
    print("Resonance passed.", trials, "forward/inverse words, min spacing", min(gaps))


if __name__ == "__main__":
    main()
