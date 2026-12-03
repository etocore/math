from fractions import Fraction as Q
from math import comb, factorial
import unittest


def atoms(k, c, h, parity):
    den = 2 ** (2*k - 1)
    out = []
    for j in range(2*k + 1):
        if j % 2 == parity:
            out.append((c + (j-k)*h, Q(comb(2*k, j), den)))
    return out


def moment(atoms_, r):
    return sum((w * x**r for x, w in atoms_), Q(0))


def functional(atoms_, f):
    return sum((w * f(x) for x, w in atoms_), Q(0))


class EvenJetHierarchyTests(unittest.TestCase):
    def test_positive_parts_are_probability_measures(self):
        for k in range(1, 8):
            for parity in (0, 1):
                aa = atoms(k, Q(1, 2), Q(1, 100), parity)
                self.assertTrue(all(w > 0 for _, w in aa))
                self.assertEqual(sum((w for _, w in aa), Q(0)), 1)
            self.assertEqual(len(atoms(k, Q(1, 2), Q(1, 100), 1)), k)
            self.assertEqual(len(atoms(k, Q(1, 2), Q(1, 100), 0)), k+1)

    def test_moments_match_through_degree_2k_minus_1(self):
        c, h = Q(7, 15), Q(1, 200)
        for k in range(1, 7):
            even = atoms(k, c, h, 0)
            odd = atoms(k, c, h, 1)
            for r in range(2*k):
                self.assertEqual(moment(even, r), moment(odd, r))

    def test_first_omitted_monomial_gap(self):
        c, h = Q(9, 20), Q(1, 80)
        for k in range(1, 7):
            even = atoms(k, c, h, 0)
            odd = atoms(k, c, h, 1)
            gap = moment(even, 2*k) - moment(odd, 2*k)
            want = Q(factorial(2*k), 2 ** (2*k - 1)) * h ** (2*k)
            self.assertEqual(gap, want)

    def test_k2_recovers_project_countermodel_weights(self):
        c, h = Q(1, 2), Q(1, 100)
        odd = atoms(2, c, h, 1)
        even = atoms(2, c, h, 0)
        self.assertEqual(odd, [(c-h, Q(1, 2)), (c+h, Q(1, 2))])
        self.assertEqual(even, [(c-2*h, Q(1, 8)), (c, Q(3, 4)), (c+2*h, Q(1, 8))])

    def test_k3_explicit_weights(self):
        c, h = Q(1, 2), Q(1, 100)
        odd = atoms(3, c, h, 1)
        even = atoms(3, c, h, 0)
        self.assertEqual([w for _, w in odd], [Q(3,16), Q(5,8), Q(3,16)])
        self.assertEqual([w for _, w in even], [Q(1,32), Q(15,32), Q(15,32), Q(1,32)])

    def test_alternative_avoids_half_h_bands(self):
        c, h = Q(1, 2), Q(1, 100)
        for k in range(1, 7):
            base = atoms(k, c, h, 1)
            alt = atoms(k, c, h, 0)
            for xb, _ in base:
                lo, hi = xb-h/2, xb+h/2
                self.assertTrue(all(not (lo <= xa <= hi) for xa, _ in alt))

    def test_polynomial_functional_gap_matches_moment_computation(self):
        c, h = Q(2, 5), Q(1, 90)
        for k in range(1, 5):
            even = atoms(k, c, h, 0)
            odd = atoms(k, c, h, 1)
            # f(x)=x^(2k)+3x^(2k-1)-7x+11: lower terms cancel exactly.
            f = lambda x, k=k: x**(2*k) + 3*x**(2*k-1) - 7*x + 11
            gap = functional(even, f) - functional(odd, f)
            want = Q(factorial(2*k), 2 ** (2*k - 1)) * h ** (2*k)
            self.assertEqual(gap, want)


if __name__ == "__main__":
    unittest.main()
