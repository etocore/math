"""The incidence-only algorithm. No integer point values or moduli enter this file."""
from collections import defaultdict

class Geometry:
    """Table entries are sets of opaque layer IDs at which the pair loss saturates.
    The table keys in both directions are opaque point IDs.
    """

    def __init__(self, table, layers, origin, unit):
        self.o = origin
        self.u = unit
        self.points = tuple(table)
        self.twin = {}
        signatures = {}
        for p in self.points:
            key = tuple(table[p][q] for q in self.points)
            self.twin[p] = signatures.setdefault(key, p)
        self.points = tuple(signatures.values())
        self.o, self.u = self.twin[self.o], self.twin[self.u]
        self.profiles = {}
        self.byprofile = {}
        for p in self.points:
            index = defaultdict(set)
            self.profiles[p] = {}
            for q in self.points:
                profile = layers if p == q else table[p][q]
                self.profiles[p][q] = profile
                index[profile].add(q)
            self.byprofile[p] = index
        self.neg = {}
        for p in self.points:
            if p == self.o:
                self.neg[p] = p
            else:
                self.neg[p], = self.byprofile[self.o][self.profiles[self.o][p]] - {p}
        self.halves = {}
        for p in self.points:
            d = self.add(p, p)
            if d is not None:
                assert d not in self.halves
                self.halves[d] = p

    def add(self, a, b):
        a,b = self.twin[a], self.twin[b]
        P,near,o = self.profiles,self.byprofile,self.o
        options = near[b][P[a][o]] & near[a][P[b][o]]
        if a == b and a != o:
            options.discard(o)
        if not options:
            return None
        out, = options
        return out

    def square(self, x):
        x = self.twin[x]
        P,near,o = self.profiles,self.byprofile,self.o
        first = P[x][o] | P[x][self.u]
        second = P[x][o] | P[x][self.neg[self.u]]
        candidates = near[x][first] & near[self.neg[x]][second]
        if not candidates:
            return None
        y, = candidates
        return y

    def multiply(self, a, b):
        a,b = self.twin[a], self.twin[b]
        s = self.add(a, b)
        t = self.add(a, self.neg[b])
        ss,tt = self.square(s),self.square(t)
        q = self.add(ss, self.neg[tt])
        return self.halves[self.halves[q]]
