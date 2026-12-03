from fractions import Fraction as F
from dataclasses import replace
from random import Random
import unittest
from light_cut import (I,Model,Mediator,rat,peval,legendre,gauss_rule,pi_interval,
    benchmark_model,amplitude_beta,gram_square,rational_integrand,analytic_bounds,
    gauss_cauchy_error,integrate_cut,tree_moments,real_amplitude_cap,residual_volume_bound)
from run_light_cut import calculate,quadratic_budget


class LightCutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model=benchmark_model()
        cls.integral=integrate_cut(cls.model)

    def test_directed_interval_random_rationals(self):
        rng=Random(196)
        for _ in range(250):
            a=F(rng.randint(-90,90),rng.randint(1,91));b=F(rng.randint(-90,90),rng.randint(1,91))
            x,y=I.of(a),I.of(b)
            self.assertTrue((x+y).contains(a+b));self.assertTrue((x-y).contains(a-b))
            self.assertTrue((x*y).contains(a*b))
            if b:self.assertTrue((x/y).contains(a/b))

    def test_interval_endpoint_operations(self):
        a,b=I.bounds(F(-3,7),F(2,5)),I.bounds(F(-1,4),F(7,9))
        for x in (F(-3,7),F(0),F(2,5)):
            for y in (F(-1,4),F(0),F(7,9)):
                self.assertTrue((a*b).contains(x*y))
                self.assertTrue((a+b).contains(x+y))
        with self.assertRaises(ValueError):a/b

    def test_invalid_types_rejected(self):
        for value in (True,False,0.5,'1/2'):
            with self.assertRaises(ValueError):rat(value)
        with self.assertRaises(ValueError):I(2,1)
        with self.assertRaises(ValueError):I.of(2)**True

    def test_gauss_weights_positive_and_exactness(self):
        for n in (4,8,12):
            rule=gauss_rule(n)
            self.assertEqual(len(rule),n)
            for r in range(2*n):
                value=sum((w*x**r for x,w in rule),I.of(0))
                self.assertTrue(value.contains(F(2,r+1)if r%2==0 else F(0)))

    def test_gauss_remainder_on_first_nonexact_monomial(self):
        n=8;rule=gauss_rule(n)
        q=sum((w*x**(2*n)for x,w in rule),I.of(0))
        # Analytic |z|<=2 for unit disks around [-1,1].
        e=gauss_cauchy_error(n,F(2),F(1),F(2)**(2*n))
        self.assertTrue((q+I.bounds(-e,e)).contains(F(2,2*n+1)))
        self.assertLess(q.upper(),F(2,2*n+1))

    def test_pi_machin_enclosure(self):
        p=pi_interval()
        lower=F('3.14159265358979323846264338327950288419716939937510582')
        upper=lower+F(1,10**53)
        self.assertGreater(p.lower(),lower);self.assertLess(p.upper(),upper)

    def test_invalid_kinematic_domains(self):
        with self.assertRaises(ValueError):replace(self.model,beta_max=F(1,3)).validate()
        with self.assertRaises(ValueError):replace(self.model,mediators=(Mediator(F(1,2),(F(1),F(0),F(0))),)).validate()
        with self.assertRaises(ValueError):replace(self.model,mediators=(Mediator(F(2),(F(1),F(2),F(1))),)).validate()
        with self.assertRaises(ValueError):analytic_bounds(self.model,0,F(1))
        with self.assertRaises(ValueError):integrate_cut(self.model,n=3)

    def test_beta_matches_original_amplitude(self):
        m=self.model;m2=m.m2
        for beta in (F(0),F(1,7),F(1,3),F(1,2)):
            s=4*m2/(1-beta*beta)
            for cosine in (F(-1),F(0),F(1)):
                u=-(s-4*m2)*(1+cosine)/2
                direct=tuple(sum((p.gram[j]*(1/(p.delta+2*m2-s)+1/(p.delta+2*m2-u)-2/p.delta)
                                  for p in m.mediators),F(0))for j in range(3))
                self.assertEqual(amplitude_beta(m,beta,cosine),direct)

    def test_phase_space_change_of_variables(self):
        m=self.model;a=2*m.m2;beta=F(2,5);cosine=F(1,3)
        omega=a*(1+beta*beta)/(1-beta*beta)
        derivative=4*a*beta/(1-beta*beta)**2
        for r in range(7):
            original=m.cutoff**(2*r+2)*beta*derivative/(32*omega**(2*r+3))
            vals=tuple(original*q for q in gram_square(amplitude_beta(m,beta,cosine)))
            self.assertEqual(rational_integrand(m,r,beta,cosine),vals)

    def test_cut_is_symmetric_psd(self):
        for a,b,d in self.integral.entries:
            self.assertGreater(a.lower(),0);self.assertGreater(d.lower(),0)
            self.assertGreater((a*d-b*b).lower(),0)

    def test_threshold_nonzero_and_beta_suppression(self):
        m=self.model
        at=amplitude_beta(m,F(0),F(0))
        self.assertGreater(at[0],0)
        self.assertEqual(rational_integrand(m,0,F(0),F(0)),(F(0),)*3)

    def test_cutoff_below_all_heavy_and_four_light_thresholds(self):
        m=self.model
        self.assertEqual(m.beta_max**2,(m.cutoff-2*m.m2)/(m.cutoff+2*m.m2))
        self.assertLess(2*m.m2+m.cutoff,min(p.delta+2*m.m2 for p in m.mediators))
        self.assertLess(2*m.m2+m.cutoff,16*m.m2)
        self.assertEqual((m.cutoff/(2*m.m2))**2,F(25,9))

    def test_independent_quadrature_orders_overlap(self):
        other=integrate_cut(self.model,n=10,panels=16)
        for r in range(7):
            for j in range(3):
                a,b=self.integral.entries[r][j],other.entries[r][j]
                self.assertLessEqual(max(a.lower(),b.lower()),min(a.upper(),b.upper()))

    def test_numerical_precision_is_explicit(self):
        self.assertLess(max(a.radius()for row in self.integral.entries for a in row),F(1,10**21))
        self.assertTrue(all(e>0 for e in self.integral.quadrature_errors))

    def test_alpha_scaling_leading_cut_and_tree(self):
        small=benchmark_model(F(1,20));value=integrate_cut(small,n=8,panels=8)
        for r in range(7):
            for j in range(3):
                a,b=value.entries[r][j],self.integral.entries[r][j]/16
                self.assertLessEqual(max(a.lower(),b.lower()),min(a.upper(),b.upper()))
        for key,v in tree_moments(small).items():self.assertEqual(v,tree_moments(self.model)[key]/4)

    def test_zero_channel_has_zero_weak_cut(self):
        value=integrate_cut(benchmark_model(kappa=F(0)),max_order=1,n=8,panels=8)
        for row in value.entries:
            self.assertTrue(row[1].contains(0));self.assertTrue(row[2].contains(0))

    def test_physical_corner_bounds_tree_amplitude(self):
        cap=real_amplitude_cap(self.model)
        for beta in [F(j,20)for j in range(11)]:
            for zeta in [F(j,5)for j in range(-5,6)]:
                a,b,d=amplitude_beta(self.model,beta,zeta)
                self.assertGreaterEqual(a,0);self.assertGreaterEqual(d,0)
                self.assertGreaterEqual(a*d,b*b);self.assertLessEqual(a+d,cap)

    def test_conditional_remainder_budget_exact(self):
        for a,d in ((F(1,10),F(1,100)),(F(100),F(1,10**20)),(F(0),F(2))):
            eta=quadratic_budget(a,d)
            self.assertGreater(eta,0);self.assertLessEqual(eta*eta+2*a*eta,d)
        self.assertGreater(residual_volume_bound(self.model,6),residual_volume_bound(self.model,0))

    def test_report_does_not_claim_full_QFT_certificate(self):
        report=calculate()
        self.assertIn('not_established',report['status'])
        self.assertEqual(report['physical_status']['full_one_loop_amplitude'],'not computed')
        self.assertEqual(report['physical_status']['spectral_bands_from_actual_full_data'],'not certified')
        for row in report['tree_reference_margins']:
            self.assertFalse(row['eta_is_proved_for_actual_QFT'])
            self.assertLess(F(row['leading_low_cut_functional'][1]),0)

    def test_radiative_annihilator_positive(self):
        report=calculate()
        r=report['radiative_annihilator']
        self.assertEqual(r['tree_functional'],'0')
        self.assertGreater(F(r['leading_low_cut_functional'][0]),0)


if __name__=='__main__':unittest.main()
