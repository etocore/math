from fractions import Fraction
from math import comb, factorial
import unittest


def measures(k, c, h):
    den = 2 ** (2 * k - 1)
    even = []
    odd = []
    for j in range(2 * k + 1):
        z = j - k
        atom = (c + h * z, Fraction(comb(2 * k, j), den), z)
        (even if j % 2 == 0 else odd).append(atom)
    return even, odd


def matrix_moment(atoms, r, kappa):
    # Symmetric 2x2 matrix in independent entries (11,12,22).
    m11 = Fraction(0)
    m12 = Fraction(0)
    m22 = Fraction(0)
    for x, w, z in atoms:
        xr = x ** r
        q = kappa * z
        m11 += w * xr
        m12 += w * xr * q
        m22 += w * xr * q * q
    return (m11, m12, m22)


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


class MatrixJetHierarchyTests(unittest.TestCase):
    def test_positive_probability_measures(self):
        for k in range(1, 7):
            c = Fraction(1, 2)
            h = Fraction(1, 4 * k)
            even, odd = measures(k, c, h)
            self.assertEqual(sum(w for _, w, _ in even), 1)
            self.assertEqual(sum(w for _, w, _ in odd), 1)
            self.assertTrue(all(w > 0 for _, w, _ in even + odd))
            self.assertTrue(all(0 < x < 1 for x, _, _ in even + odd))

    def test_matrix_moments_match_through_2k_minus_3(self):
        kappa = Fraction(7, 101)
        for k in range(2, 7):
            c = Fraction(1, 2)
            h = Fraction(1, 4 * k)
            even, odd = measures(k, c, h)
            for r in range(0, 2 * k - 2):
                self.assertEqual(
                    matrix_moment(even, r, kappa),
                    matrix_moment(odd, r, kappa),
                    msg=f"k={k}, r={r}",
                )

    def test_first_matrix_visible_defect_is_weak_diagonal(self):
        kappa = Fraction(5, 73)
        for k in range(1, 7):
            c = Fraction(1, 2)
            h = Fraction(1, 8 * k)
            even, odd = measures(k, c, h)
            r = 2 * k - 2
            diff = sub(
                matrix_moment(even, r, kappa),
                matrix_moment(odd, r, kappa),
            )
            Ak = Fraction(factorial(2 * k), 2 ** (2 * k - 1))
            self.assertEqual(diff[0], 0)
            self.assertEqual(diff[1], 0)
            self.assertEqual(diff[2], Ak * kappa * kappa * h ** (2 * k - 2))

    def test_first_pure_strong_channel_jet(self):
        kappa = Fraction(11, 97)
        for k in range(1, 7):
            c = Fraction(3, 7)
            h = Fraction(1, 20 * k)
            even, odd = measures(k, c, h)
            diff = sub(
                matrix_moment(even, 2 * k, kappa),
                matrix_moment(odd, 2 * k, kappa),
            )
            Ak = Fraction(factorial(2 * k), 2 ** (2 * k - 1))
            self.assertEqual(diff[0], Ak * h ** (2 * k))

    def test_k2_recovers_existing_three_state_matrix_countermodel(self):
        k = 2
        c = Fraction(1, 2)
        h = Fraction(1, 100)
        kappa = Fraction(1, 1000)
        even, odd = measures(k, c, h)
        self.assertEqual([(z, w) for _, w, z in odd], [(-1, Fraction(1, 2)), (1, Fraction(1, 2))])
        self.assertEqual(
            [(z, w) for _, w, z in even],
            [(-2, Fraction(1, 8)), (0, Fraction(3, 4)), (2, Fraction(1, 8))],
        )
        self.assertEqual(
            sub(matrix_moment(even, 2, kappa), matrix_moment(odd, 2, kappa)),
            (0, 0, 3 * kappa * kappa * h * h),
        )

    def test_k3_explicit_matrix_defect(self):
        k = 3
        c = Fraction(1, 2)
        h = Fraction(1, 100)
        kappa = Fraction(1, 10000)
        even, odd = measures(k, c, h)
        self.assertEqual(
            [(z, w) for _, w, z in odd],
            [(-2, Fraction(3, 16)), (0, Fraction(5, 8)), (2, Fraction(3, 16))],
        )
        self.assertEqual(
            [(z, w) for _, w, z in even],
            [(-3, Fraction(1, 32)), (-1, Fraction(15, 32)),
             (1, Fraction(15, 32)), (3, Fraction(1, 32))],
        )
        for r in range(4):
            self.assertEqual(matrix_moment(even, r, kappa), matrix_moment(odd, r, kappa))
        self.assertEqual(
            sub(matrix_moment(even, 4, kappa), matrix_moment(odd, 4, kappa)),
            (0, 0, Fraction(45, 2) * kappa * kappa * h ** 4),
        )
        self.assertEqual(
            sub(matrix_moment(even, 6, kappa), matrix_moment(odd, 6, kappa))[0],
            Fraction(45, 2) * h ** 6,
        )

    def test_wedge_scale(self):
        # det[(1,kappa z_i),(1,kappa z_j)] = kappa (z_j-z_i).
        kappa = Fraction(13, 211)
        for zi, zj in [(-3, -1), (-1, 1), (0, 2), (-2, 3)]:
            det = 1 * (kappa * zj) - 1 * (kappa * zi)
            self.assertEqual(det, kappa * (zj - zi))


if __name__ == "__main__":
    unittest.main()
