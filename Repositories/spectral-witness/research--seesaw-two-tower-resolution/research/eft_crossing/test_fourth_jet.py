from fractions import Fraction as Q
import unittest


def poly_eval(coeffs, x):
    out = Q(0)
    for a in reversed(coeffs):
        out = out * x + a
    return out


def fourth_stencil(coeffs, c, h):
    vals = [poly_eval(coeffs, c + k*h) for k in (-2, -1, 0, 1, 2)]
    return (vals[0] - 4*vals[1] + 6*vals[2] - 4*vals[3] + vals[4]) / 8


def deriv4(coeffs):
    out = []
    for k, a in enumerate(coeffs):
        if k >= 4:
            out.append(a * k*(k-1)*(k-2)*(k-3))
    return out


class FourthJetTests(unittest.TestCase):
    def test_annihilates_every_cubic(self):
        c, h = Q(7, 13), Q(2, 101)
        for coeffs in (
            [Q(1)],
            [Q(3), Q(-2)],
            [Q(5), Q(7), Q(-11)],
            [Q(-4), Q(3), Q(9), Q(17)],
        ):
            self.assertEqual(fourth_stencil(coeffs, c, h), 0)

    def test_x4_gap_is_exactly_3h4(self):
        for c in (Q(1, 3), Q(1, 2), Q(5, 8)):
            for h in (Q(1, 100), Q(3, 80)):
                self.assertEqual(
                    fourth_stencil([0, 0, 0, 0, 1], c, h),
                    3*h**4,
                )

    def test_x5_gap_is_exactly_15c_h4(self):
        c, h = Q(4, 7), Q(1, 50)
        self.assertEqual(
            fourth_stencil([0, 0, 0, 0, 0, 1], c, h),
            15*c*h**4,
        )

    def test_polynomial_linearity_and_cubic_quotient(self):
        c, h = Q(1, 2), Q(1, 37)
        f = [Q(9), Q(-3), Q(5), Q(11), Q(7), Q(-2)]
        cubic = [Q(100), Q(4), Q(-9), Q(23)]
        lifted = f[:]
        for i, a in enumerate(cubic):
            lifted[i] += a
        self.assertEqual(fourth_stencil(f, c, h), fourth_stencil(lifted, c, h))

    def test_three_point_and_two_point_measures_equal_stencil(self):
        # mu3 - mu2 equals one eighth of the centered fourth finite difference.
        c, h = Q(1, 2), Q(1, 40)
        coeffs = [Q(2), Q(-5), Q(7), Q(3), Q(11), Q(-13), Q(17)]
        mu2 = (poly_eval(coeffs, c-h) + poly_eval(coeffs, c+h)) / 2
        mu3 = (poly_eval(coeffs, c-2*h) + 6*poly_eval(coeffs, c)
               + poly_eval(coeffs, c+2*h)) / 8
        self.assertEqual(mu3-mu2, fourth_stencil(coeffs, c, h))

    def test_x6_formula(self):
        c, h = Q(3, 5), Q(1, 30)
        # Useful higher-order regression: central fourth difference contains
        # the fourth jet plus the expected h^6 correction.
        self.assertEqual(
            fourth_stencil([0, 0, 0, 0, 0, 0, 1], c, h),
            15*h**4*(3*c**2 + h**2),
        )


if __name__ == "__main__":
    unittest.main()
