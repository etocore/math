import unittest
from fractions import Fraction as F

from seesaw_resolution import (
    anomalous_moment, baseline_centered_defect_lower, binomial_normal,
    canonical_a1_interval, canonical_normal_three, canonical_normal_two,
    coherent_single_from_a1, common_phase_anomalous_gap_stencil,
    nambu_defect, normal_moment, pairwise_defect, phase_robust_band_lower,
    scalar_moment, sqrt_interval, support_lower_budget, support_upper_budget,
    two_state_common_phase_defect,
)


class SeesawResolutionTests(unittest.TestCase):
    def states(self):
        # exact square supports with several rational unit phases
        return [
            (F(1,4),F(1,2),F(2,5),(F(1),F(0))),
            (F(9,16),F(3,4),F(1,3),(F(0),F(1))),
            (F(16,25),F(4,5),F(7,20),(F(3,5),F(4,5))),
        ]

    def test_pairwise_identity(self):
        s=self.states()
        for q in range(1,6):
            self.assertEqual(nambu_defect(s,q),pairwise_defect(s,q))
            self.assertGreaterEqual(nambu_defect(s,q),0)

    def test_common_phase_defect_is_mass_geometry(self):
        s=[(F(1,4),F(1,2),F(2,5),(F(1),F(0))),
           (F(9,16),F(3,4),F(3,5),(F(1),F(0)))]
        expected=F(2,5)*F(3,5)*(F(1,2)-F(3,4))**2
        self.assertEqual(nambu_defect(s,1),expected)

    def test_degenerate_mass_phase_geometry(self):
        s=[(F(1,4),F(1,2),F(1,2),(F(1),F(0))),
           (F(1,4),F(1,2),F(1,2),(F(0),F(1)))]
        self.assertEqual(nambu_defect(s,1),F(1,8))

    def test_single_state_saturates_mixed_positivity(self):
        s=[(F(9,25),F(3,5),F(7,11),(F(3,5),F(4,5)))]
        for q in range(1,5):
            self.assertEqual(nambu_defect(s,q),0)

    def test_normal_2_vs_3_match_through_cubic(self):
        c,h=F(1,2),F(1,20)
        mu2=binomial_normal(2,c,h,1)
        mu3=binomial_normal(2,c,h,0)
        self.assertEqual(len(mu2),2)
        self.assertEqual(len(mu3),3)
        for n in range(4):
            self.assertEqual(scalar_moment(mu2,n),scalar_moment(mu3,n))
        self.assertNotEqual(scalar_moment(mu2,4),scalar_moment(mu3,4))
        self.assertEqual(scalar_moment(mu3,4)-scalar_moment(mu2,4),3*h**4)

    def test_general_k_normal_ambiguity(self):
        c,h=F(2),F(1,50)
        for k in range(1,7):
            a=binomial_normal(k,c,h,1)
            b=binomial_normal(k,c,h,0)
            for n in range(2*k):
                self.assertEqual(scalar_moment(a,n),scalar_moment(b,n))

    def test_stencil_annihilates_cubic_kernel_values(self):
        c,h=F(3,4),F(1,10)
        for deg in range(4):
            vals=[(c+j*h)**deg for j in (-2,-1,0,1,2)]
            self.assertEqual(common_phase_anomalous_gap_stencil(c,h,1,vals),0)

    def test_stencil_x4_gap(self):
        c,h=F(3,4),F(1,10)
        vals=[(c+j*h)**4 for j in (-2,-1,0,1,2)]
        self.assertEqual(common_phase_anomalous_gap_stencil(c,h,1,vals),3*h**4)

    def test_anomalous_moment_definition(self):
        s=self.states()
        a=anomalous_moment(s,1)
        expected=(F(0),F(0))
        for x,sx,r,(pr,pi) in s:
            expected=(expected[0]+pr*r*sx, expected[1]+pi*r*sx)
        self.assertEqual(a,expected)

    def test_sqrt_interval_contains_exact_square_and_nonsquare(self):
        self.assertEqual(sqrt_interval(F(441,841)),(F(21,29),F(21,29)))
        lo,hi=sqrt_interval(F(1,2),120)
        self.assertLessEqual(lo*lo,F(1,2))
        self.assertGreaterEqual(hi*hi,F(1,2))
        self.assertLess(hi-lo,F(1,2**119))

    def test_phase_robust_written_lower_bound_at_budget(self):
        h=F(1,100)
        eps=support_lower_budget(h)
        self.assertEqual(phase_robust_band_lower(h,eps),F(1,4))
        self.assertLess(support_lower_budget(h),support_upper_budget(h))

    def test_canonical_three_state_matches_B0_to_B3_and_avoids_bands(self):
        c,h=F(1,2),F(1,100)
        a=canonical_normal_two(c,h)
        b=canonical_normal_three(c,h)
        for n in range(4):
            self.assertEqual(scalar_moment(a,n),scalar_moment(b,n))
        bands=((c-F(3,2)*h,c-F(1,2)*h),(c+F(1,2)*h,c+F(3,2)*h))
        for x,r in b:
            self.assertTrue(all(not (lo <= x <= hi) for lo,hi in bands))

    def test_common_phase_A1_countermodel_gap_is_below_15h4(self):
        c,h=F(1,2),F(1,100)
        a=canonical_a1_interval(canonical_normal_two(c,h),220)
        b=canonical_a1_interval(canonical_normal_three(c,h),220)
        # Bound |b-a| using interval endpoints only.
        gap=max(abs(b[0]-a[1]),abs(b[1]-a[0]))
        self.assertLessEqual(gap,F(15)*h**4)

    def test_exact_h2_coherence_scale_and_single_state_obstruction(self):
        # Rational unit-circle pair: x_-=400/841, x_+=441/841,
        # c=1/2 and h=41/1682. Baseline A1 is rational.
        c=F(1,2); h=F(41,1682)
        sm,sp=F(20,29),F(21,29)
        a1=(sm+sp)/2
        d=two_state_common_phase_defect(c,sm,sp)
        self.assertEqual(d,c-a1*a1)
        self.assertGreater(d,0)
        # One coherent state matches B0 and A1 exactly; its B1 discrepancy is D1.
        one=coherent_single_from_a1(a1)
        self.assertEqual(scalar_moment(one,0),1)
        self.assertEqual(c-scalar_moment(one,1),d)
        # D1 is genuinely quadratic in h at this explicit collision.
        ratio=d/h**2
        self.assertGreater(ratio,F(1,2))
        self.assertLess(ratio,F(51,100))

    def test_baseline_centered_defect_lower_is_positive_at_small_h2_noise(self):
        c=F(1,2); sm,sp=F(20,29),F(21,29)
        a1=(sm+sp)/2
        d=two_state_common_phase_defect(c,sm,sp)
        eps=d/F(10)
        self.assertGreater(baseline_centered_defect_lower(c,a1,eps),0)

    def test_invalid_support_helpers_rejected(self):
        with self.assertRaises(ValueError):
            support_lower_budget(F(1,4))
        with self.assertRaises(ValueError):
            phase_robust_band_lower(F(1,100),F(-1))
        with self.assertRaises(ValueError):
            sqrt_interval(F(-1),32)


if __name__ == '__main__':
    unittest.main()
