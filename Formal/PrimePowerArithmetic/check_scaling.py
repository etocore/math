"""Scaling laws, reversible decoder and independently mixed phase taps. Python 3.10+."""
from fractions import Fraction
from itertools import combinations
from math import comb, isqrt, prod
from random import Random
import json


def odd_primes(n):
    out, q = [], 3
    while len(out) < n:
        if all(q % p for p in out if p*p <= q):
            out.append(q)
        q += 2
    return tuple(out)


def centered(x, p):
    return (x+p//2)%p-p//2


def lift(bins, M):
    """Closest of two circular half-angle lifts, using exact dyadic arithmetic."""
    s, den = bins[-1], 8
    for b in reversed(bins[:-1]):
        if abs(centered(8*s-2*den*b, 16*den)) > 4*den:
            s += den
        den *= 2
    return ((2*M*s+den)//(2*den)) % M


class Rings:
    def __init__(self, n, t, bound=None):
        assert 1 <= t and 2*t < n
        self.n, self.t, self.p = n, t, odd_primes(n)
        self.K = prod(self.p[:n-2*t])
        self.B = self.K-1 if bound is None else bound
        assert 0 <= self.B < self.K
        self.M = M = prod(self.p)
        self.L = M.bit_length()
        self.errors = [[1]*(t+1) for _ in range(n+1)]
        for i in range(n-1,-1,-1):
            for j in range(1,t+1):
                self.errors[i][j] = self.errors[i+1][j]+(self.p[i]-1)*self.errors[i+1][j-1]
        self.V = self.errors[0][t]
        self.weights = [pow(M//p,-1,p) for p in self.p]
        self.taps = [[centered((1<<j)*a,p) for p,a in zip(self.p,self.weights)]
                     for j in range(self.L)]
        self.D = 8*sum(p-1 for p in self.p)

    def word(self, x):
        return tuple(x%p for p in self.p)

    def crt(self, y):
        return sum((self.M//p)*a*r for p,a,r in zip(self.p,self.weights,y))%self.M

    def measure(self, y, signs):
        # Ring i has phase y[i]/p[i] plus signs[i]/D turns. The same
        # uncertain phase feeds every tap. No recovered integer enters here.
        den = self.M*self.D
        local = [v*(self.M//p)*self.D+s*self.M for v,p,s in zip(y,self.p,signs)]
        return [((16*sum(a*x for a,x in zip(row,local))+den)//(2*den))%8
                for row in self.taps]

    def prefixes(self, observed):
        # Only a bounded denominator approximation and a distance check.
        N = self.M
        for drop in range(2*self.t+1):
            z = observed % N
            r = Fraction(2*z-self.B,2*N).limit_denominator(isqrt(N//self.K))
            if N % r.denominator == 0:
                candidate = z-r.numerator*(N//r.denominator)
                if 0 <= candidate <= self.B:
                    wrong = sum((observed-candidate)%p != 0 for p in self.p)
                    if wrong <= self.t:
                        return candidate,drop
            N //= self.p[-1-drop]
        return None,None

    def direct(self, observed):
        # Integer equivalent of testing product harmonics and reading their winding.
        for support in combinations(self.p,self.t):
            h = prod(support)
            u = h*(2*observed-self.B)
            winding = (u+self.M)//(2*self.M)
            if abs(u-2*self.M*winding) < h*self.K:
                v = (observed-winding*(self.M//h))%self.M
                if v <= self.B:
                    return v
        return None

    def rank(self, delta):
        # Lexicographic rank among sparse error records, zero ranks first.
        left, tag = self.t, 0
        for i,d in enumerate(delta):
            if d:
                assert left > 0
                tag += self.errors[i+1][left]+(d-1)*self.errors[i+1][left-1]
                left -= 1
        return tag

    def unrank(self, tag):
        if not 0 <= tag < self.V:
            return self.word(0)
        left, out = self.t, []
        for i in range(self.n):
            skip = self.errors[i+1][left]
            if tag < skip:
                out.append(0)
            else:
                left -= 1
                d,tag = divmod(tag-skip,self.errors[i+1][left])
                out.append(d+1)
        assert tag == 0
        return tuple(out)

    def label(self, y):
        # After discretization the circuit uses canonical sectors. Recomputing
        # clean taps here avoids assuming the value of a noise sample on undo.
        obs = lift(self.measure(y,[0]*self.n),self.M)
        x,_ = self.prefixes(obs)
        return 0 if x is None else self.rank(tuple((v-x)%p for v,p in zip(y,self.p)))

    def move(self, y, tag, sign):
        return tuple((v+sign*d)%p for v,d,p in zip(y,self.unrank(tag),self.p))

    def forward(self, y, record):
        tag = record ^ self.label(y)
        return self.move(y,tag,-1),tag

    def inverse(self, z, tag):
        y = self.move(z,tag,1)
        return y,tag ^ self.label(y)

    def witness(self):
        # At bound K, a single received word is close to both zero and K.
        mix = self.word(0)[:self.n-self.t]+self.word(self.K)[self.n-self.t:]
        for x in (0,self.K):
            assert sum(a!=b for a,b in zip(mix,self.word(x))) == self.t
        # The same split supplies the two closest phase offsets.
        r = self.crt(mix)
        other = self.word(r-self.K+self.B)
        assert sum(a!=b for a,b in zip(other,self.word(self.B))) == self.t
        assert (r-self.crt(other))%self.M == self.K-self.B

    def check_supports(self):
        # Constructively check the prefix lemma for every possible support.
        count = 0
        for k in range(self.t+1):
            for bad in combinations(self.p,k):
                N,D = self.M,prod(bad)
                bal = low = drop = 0
                for j,p in enumerate(reversed(self.p),1):
                    bal += -1 if p in bad else 1
                    if bal < low:
                        low,drop = bal,j
                assert drop <= 2*self.t
                for p in reversed(self.p[self.n-drop:]):
                    N //= p
                    if p in bad:
                        D //= p
                assert D*D*self.K <= N
                count += 1
        return count


def run():
    rng = Random(4821)
    results = []
    for n,t,bound in [(7,1,10920),(7,2,None),(9,2,10920),(11,3,10920),
                      (15,5,10920),(21,8,10920),(31,13,10920),(63,29,10920),(63,15,None)]:
        c = Rings(n,t,bound)
        c.witness()
        supports = c.check_supports() if n<=21 else None
        worst = 0
        for j in range(100):
            x = [0,c.B,c.B//2,rng.randrange(c.B+1)][j%4]
            active = rng.sample(range(n),j%(t+1) if j<50 else t)
            if j==99:
                active = range(n-t,n)
            delta = tuple(rng.randrange(1,p) if i in active else 0 for i,p in enumerate(c.p))
            y = tuple((x+d)%p for d,p in zip(delta,c.p))
            signs = [rng.choice((-1,1)) for _ in range(n)]
            observed = lift(c.measure(y,signs),c.M)
            assert c.word(observed) == y
            got,drop = c.prefixes(observed)
            assert got == x
            worst = max(worst,drop)
            if n<=15:
                assert c.direct(observed)==x
            z,r = c.forward(y,0)
            assert z==c.word(x) and c.unrank(r)==delta and c.inverse(z,r)==(y,0)
            # Also exercise nonblank records on arbitrary sector states.
            raw = c.word(rng.randrange(c.M))
            aux = rng.randrange(1<<(c.V-1).bit_length())
            assert c.inverse(*c.forward(raw,aux)) == (raw,aux)
        results.append(dict(n=n,t=t,bound=c.B,capacity=c.K,states_per_word=c.V,
                            record_bits=(c.V-1).bit_length(),product_tests=comb(n,t),
                            highest_product=prod(c.p[-t:]),single_radius_turns=(c.K-c.B)/(2*c.M),
                            mixed_taps=c.L,max_local_harmonic=c.p[-1]//2,
                            safe_local_turns=1/c.D,supports_checked=supports,
                            max_dropped_in_trials=worst))
    # Full loss of uniqueness at t=2 for the original seven-ring range.
    assert Rings(7,2).K==105
    # All canonical packed inputs on a five-ring grid, with quantization only.
    c = Rings(5,1)
    for s in range(c.M):
        bins = [((16*(s<<j)+c.M)//(2*c.M))%8 for j in range(c.L)]
        assert lift(bins,c.M)==s
    return results


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
