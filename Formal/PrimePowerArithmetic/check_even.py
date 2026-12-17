"""Exact finite check complementing PrimeDepth.large600. Python 3."""
from collections import Counter


def verify():
    offsets = Counter()
    for v in range(1, 600 * 600):
        m = v // 600
        for q in range(max(1, m), m + 7):
            k = min(600, v // q)
            if 1 <= k <= 600 and k*q <= v and 300*(v-1) <= 301*((k-1)*q):
                offsets[q-m] += 1
                break
        else:
            raise ValueError(f"uncovered depth {v}")
    print(sum(offsets.values()), "depths checked. First passing q-m frequencies", dict(sorted(offsets.items())))


if __name__ == "__main__":
    verify()
