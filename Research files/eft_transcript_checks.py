#!/usr/bin/env python3
"""Reproducible checks of the uploaded EFT conversation transcript.

Run: python -S eft_transcript_checks.py
Python standard library only. These are independent arithmetic checks, NOT a
Lean build, NOT experimental data analysis, and NOT a proof of a resolution law.
The weak-checker test mirrors the predicate printed on PDF pages 18-19; it does
not describe the stronger checker in etocore/spectral-witness.
"""
from fractions import Fraction as F
from math import sqrt
import unittest


def det2(a, b, c, d):
    return a * d - b * c


def transcript_matrix(h, kappa):
    return (F(1), 1 - h**2, 1 - h**2, 1 - 2*h**2 + kappa**2)


def claimed_det(h, kappa):
    return h**2 * (kappa**2 + h**2 - h**4 / 4)


def weak_pdf_predicate(moment_values, errors, basis, beta, intervals):
    """Exactly the acceptance conditions printed in checkPencilIdentities."""
    if len(moment_values) != 6 or len(errors) != 6:
        return False
    if len(basis) != 2 or any(len(row) != 2 for row in basis):
        return False
    if det2(*basis[0], *basis[1]) == 0:
        return False
    return all(lo <= hi for lo, hi in intervals) and beta > 0


def scalar_pencils_used_in_pdf(h, kappa, perturbations):
    """The PDF's y_r/H0/H1 dependency path; kappa does not enter it.

    Conditioning on the same perturbations corresponds to the same seed in the
    printed sweep. This does not reimplement the unused e_r calculation.
    """
    y = [((1-h)**r + (1+h)**r) / 2 + perturbations[r] for r in range(6)]
    return ((y[0], y[1], y[1], y[2]), (y[1], y[2], y[2], y[3]))


class TranscriptChecks(unittest.TestCase):
    def test_false_determinant_claim(self):
        h, k = F(1, 10), F(1, 5)
        self.assertEqual(det2(*transcript_matrix(h, k)), F(399, 10000))
        self.assertEqual(claimed_det(h, k), F(1999, 4000000))
        self.assertNotEqual(det2(*transcript_matrix(h, k)), claimed_det(h, k))

    def test_false_trace_claim(self):
        h, k = F(1, 10), F(1, 5)
        a, _, _, d = transcript_matrix(h, k)
        self.assertEqual(a + d, F(101, 50))
        self.assertNotEqual(a + d, 2 - 3*h**2 + k**2)

    def test_sweep_pencils_ignore_kappa(self):
        perturbations = [F(i-2, 100000) for i in range(6)]
        self.assertEqual(
            scalar_pencils_used_in_pdf(F(1, 10), F(1, 20), perturbations),
            scalar_pencils_used_in_pdf(F(1, 10), F(19, 20), perturbations))

    def test_rotation_does_not_change_column_angle(self):
        # Exact point on the unit circle: c=3/5, k=4/5.
        c, k = F(3, 5), F(4, 5)
        v1, v2 = (c, k), (-k, c)
        self.assertEqual(sum(a*b for a, b in zip(v1, v2)), 0)
        self.assertEqual(sum(a*a for a in v1), 1)
        self.assertEqual(sum(a*a for a in v2), 1)

    def test_pdf_checker_accepts_unrelated_intervals(self):
        self.assertTrue(weak_pdf_predicate(
            [F(0)]*6, [F(0)]*6, [[F(1), F(0)], [F(0), F(1)]],
            F(1), [(F(100), F(101)), (F(200), F(201))]))

    def test_logged_metric_floor_is_impossible_for_supplied_matrix(self):
        mu = list(map(F, ['1.02', '0.97', '1.05', '0.92']))
        a, b, d = mu[0], mu[1], sum(mu)/len(mu)
        beta_logged = F(1023, 1000)
        self.assertEqual(d, F(99, 100))
        # A negative diagonal entry excludes positive semidefiniteness.
        self.assertEqual(a - beta_logged, F(-3, 1000))
        self.assertLess(a - beta_logged, 0)
        actual_min = (float(a+d) - sqrt(float((a-d)**2 + 4*b*b))) / 2
        self.assertAlmostEqual(actual_min, 0.034884027551344676)

    def test_corrected_gram_identity_on_exact_rational_grid(self):
        # Regression checks for the separately derived identity, not a symbolic
        # proof. Rational parametrization avoids rounded trigonometry.
        for x0 in [F(1, 3), F(1, 2), F(2, 3)]:
            for h in [F(1, 100), F(1, 20), F(1, 10)]:
                for t in [F(0), F(1, 10), F(1, 3), F(1)]:
                    c, k = (1-t*t)/(1+t*t), 2*t/(1+t*t)
                    x1, x2 = x0-h, x0+h
                    a, b, d = 1+x1*x1, c*(1+x1*x2), 1+x2*x2
                    expected = 4*h*h + k*k*(1+x0*x0-h*h)**2
                    self.assertEqual(det2(a, b, b, d), expected)


if __name__ == '__main__':
    unittest.main(verbosity=2)
