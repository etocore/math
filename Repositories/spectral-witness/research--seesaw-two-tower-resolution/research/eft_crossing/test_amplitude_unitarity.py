"""Exact algebra/interval controls; these do not prove QFT existence or loop remainders."""
import unittest
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from random import Random

from amplitude_unitarity import (sqrt_bounds, kinematics, angular_polynomial,
    legendre_moment, partial_wave_convolution, partial_wave_matrices,
    absorptive_amplitude, forward_gauss, unitary_distance_floor,
    projected_tree_cap, imaginary_leading_cap, low_filter_volume,
    phase_weights, joint_phase_penalty, phase_budget)
from light_cut import (I, benchmark_model, amplitude_beta, peval, gram_square,
                       pi_interval, real_amplitude_cap, residual_volume_bound, tree_moments)
from multistate_lower import Filter, band_bound, localized


def matmul(a,b):
    return ((a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[2]),
            (a[1]*b[0]+a[2]*b[1],a[1]*b[1]+a[2]*b[2]))


def sphere_monomial(r,s,z):
    """Independent sphere average of (n_out.n)^r*(n_in.n)^s.

    Expand in cos(phi); even azimuthal moments are binom(2j,j)/4^j.
    Then integrate the resulting polynomial in cos(theta) exactly.
    """
    out=F(0)
    for j in range(0,r+1,2):
        factor=comb(r,j)*z**(r-j)*(1-z*z)**(j//2)*F(comb(j,j//2),2**j)
        for ell in range(j//2+1):
            power=r-j+s+2*ell
            if power%2==0:
                out+=factor*(-1)**ell*comb(j//2,ell)/F(power+1)
    return out


def direct_sphere(coeff,z):
    out=[[F(0),F(0)],[F(0),F(0)]]
    for r,a in enumerate(coeff):
        for s,b in enumerate(coeff):
            w=sphere_monomial(r,s,z);ab=matmul(a,b)
            for i in range(2):
                for j in range(2):out[i][j]+=w*ab[i][j]
    if out[0][1]!=out[1][0]:raise AssertionError('sphere symmetry broken')
    return out[0][0],out[0][1],out[1][1]


@lru_cache(maxsize=1)
def report():
    from run_amplitude_unitarity import calculate
    return calculate()


def example_filter(kind='channel',i=1):
    m=benchmark_model();xx=[1/p.delta**2 for p in m.mediators];h=(xx[2]-xx[0])/4
    zz=[-2,0,2];j=max((j for j in range(3)if j!=i),key=lambda j:abs(j-i))
    u=(F(1),F(0))if kind=='scalar'else(F(1,8)*zz[j]/(zz[j]-zz[i]),F(-1,zz[j]-zz[i]))
    zeros=tuple(xx[l]for l in range(3)if l!=i and(kind=='scalar'or l!=j))
    return m,Filter(xx[i],h/2,zeros,u)


class AmplitudeUnitarityTests(unittest.TestCase):
    def test_sqrt_enclosures(self):
        rng=Random(829)
        for _ in range(150):
            q=F(rng.randrange(100000),rng.randrange(1,1000));lo,hi=sqrt_bounds(q)
            self.assertLessEqual(lo*lo,q);self.assertGreaterEqual(hi*hi,q)
        for q in (F(0),F(1),F(9,16)):
            lo,hi=sqrt_bounds(q);self.assertEqual(lo,hi)

    def test_legendre_moments_exact(self):
        for ell in range(12):
            for n in range(ell):self.assertEqual(legendre_moment(ell,n),0)
            self.assertEqual(legendre_moment(ell,ell),F(2**ell*factorial(ell)**2,factorial(2*ell+1)))

    def test_sphere_convolution_noncommuting_matrices(self):
        rng=Random(731)
        for _ in range(25):
            coeff=[tuple(F(rng.randrange(-4,5),rng.randrange(1,7))for _ in range(3))
                    for _ in range(rng.randrange(1,5))]
            z=F(rng.randrange(-5,6),5)
            self.assertEqual(partial_wave_convolution(coeff,z),direct_sphere(coeff,z))

    def test_forward_polynomial_optical_identity(self):
        rng=Random(63)
        for _ in range(20):
            coeff=[tuple(F(rng.randrange(-5,6))for _ in range(3))for _ in range(5)]
            self.assertEqual(partial_wave_convolution(coeff,F(1)),direct_sphere(coeff,F(1)))
            conv=partial_wave_convolution(coeff,F(1))
            self.assertGreaterEqual(conv[0],0);self.assertGreaterEqual(conv[2],0)
            self.assertGreaterEqual(conv[0]*conv[2]-conv[1]**2,0)

    def test_constant_amplitude_normalization(self):
        a=(F(2),F(-1),F(3))
        for z in (F(-1),F(0),F(3,5),F(1)):
            self.assertEqual(partial_wave_convolution([a],z),gram_square(a))

    def test_tree_polynomial_uniform_tail(self):
        model=benchmark_model();rng=Random(41)
        for _ in range(40):
            beta=F(rng.randrange(17),32);z=F(rng.randrange(-32,33),32)
            degree=rng.randrange(1,12);p,err=angular_polynomial(model,beta,degree)
            truth=amplitude_beta(model,beta,z)
            for j in range(3):
                value=peval([row[j]for row in p],z)
                self.assertLessEqual(abs(value-truth[j]),err)

    def test_absorptive_forward_independent_gauss(self):
        model=benchmark_model()
        for beta in (F(1,4),F(2,5),F(1,2)):
            one=absorptive_amplitude(model,beta,F(1))
            two=forward_gauss(model,beta)
            for a,b in zip(one.entries,two):
                self.assertLessEqual(max(a.lower(),b.lower()),min(a.upper(),b.upper()))

    def test_absorptive_distinct_truncations_overlap(self):
        model=benchmark_model()
        for z in (F(-1),F(-3,5),F(0),F(2,3),F(1)):
            a=absorptive_amplitude(model,F(1,2),z,12)
            b=absorptive_amplitude(model,F(1,2),z,20)
            for x,y in zip(a.entries,b.entries):
                self.assertLessEqual(max(x.lower(),y.lower()),min(x.upper(),y.upper()))

    def test_threshold_imaginary_part_zero(self):
        r=absorptive_amplitude(benchmark_model(),F(0),F(-1))
        self.assertEqual(r.absorptive_tail,0)
        self.assertTrue(all(v.contains(0)for v in r.entries))
        self.assertEqual(unitary_distance_floor(benchmark_model(),F(0)),0)

    def test_imaginary_part_alpha_four_scaling(self):
        a=absorptive_amplitude(benchmark_model(),F(1,2),F(0))
        b=absorptive_amplitude(benchmark_model(F(1,100)),F(1,2),F(0))
        for x,y in zip(a.entries,b.entries):
            self.assertLessEqual(max(x.lower(),10000*y.lower()),min(x.upper(),10000*y.upper()))

    def test_zero_channel_has_no_weak_imaginary_part(self):
        p=absorptive_amplitude(benchmark_model(kappa=F(0)),F(1,2),F(1))
        self.assertTrue(p.entries[1].contains(0));self.assertTrue(p.entries[2].contains(0))

    def test_exact_unitarity_floor_rejects_old_requirement(self):
        floor=unitary_distance_floor(benchmark_model(),F(1,2))
        self.assertGreater(floor,F(17,10**6))
        self.assertLess(floor,F(18,10**6))
        audit=report()['exact_unitarity_audit']
        self.assertGreater(F(audit['floor_over_prior_target']),4000)
        self.assertTrue(audit['prior_target_incompatible_with_unitarity'])

    def test_floor_inequality_on_exact_unitary_scalar_controls(self):
        # Algebraic elastic controls, not local/crossing-symmetric QFT examples.
        for t in (F(1,100),F(1,5),F(2),F(5)):
            for c in (F(1,100),F(1,3),F(2)):
                # Exact A=t/(1-i*c*t), Im A=c*|A|^2.
                re=t/(1+c*c*t*t);im=c*t*t/(1+c*c*t*t)
                self.assertEqual(im,c*(re*re+im*im))
                distance2=(re-t)**2+im*im
                floor=c*t*t/(1+2*c*abs(t))
                self.assertGreaterEqual(distance2,floor*floor)

    def test_real_projection_separates_phases_without_false_matrix_identity(self):
        rng=Random(12)
        for _ in range(40):
            a,r,i=(tuple(F(rng.randrange(-3,4))for _ in range(3))for _ in range(3))
            u,v=F(2),F(-3)
            av=(a[0]*u+a[1]*v,a[1]*u+a[2]*v)
            rv=(r[0]*u+r[1]*v,r[1]*u+r[2]*v)
            iv=(i[0]*u+i[1]*v,i[1]*u+i[2]*v)
            norm=sum((av[k]+rv[k])**2+iv[k]**2 for k in range(2))
            diff=norm-sum(x*x for x in av)
            self.assertEqual(diff,2*sum(av[k]*rv[k]for k in range(2))+sum(x*x for x in rv)+sum(x*x for x in iv))
        # Noncommuting real/imaginary parts have an imaginary matrix commutator.
        a=(F(1),F(0),F(2));i=(F(0),F(1),F(0))
        self.assertNotEqual(matmul(a,i),matmul(i,a))

    def test_projected_caps_bound_physical_amplitude(self):
        rng=Random(9);model=benchmark_model()
        for _ in range(40):
            u=(F(rng.randrange(-5,6)),F(rng.randrange(1,6)))
            b=projected_tree_cap(model,u);n2=sum(x*x for x in u)
            beta=F(rng.randrange(17),32);z=F(rng.randrange(-8,9),8)
            aa,bb,dd=amplitude_beta(model,beta,z)
            self.assertLessEqual((aa*u[0]+bb*u[1])**2+(bb*u[0]+dd*u[1])**2,n2*b*b)

    def test_volume_improves_independent_moment_envelope(self):
        for kind in ('scalar','channel'):
            m,p=example_filter(kind);q,_=localized(p.center,p.half_width,p.zeros)
            independent=sum(abs(v)*residual_volume_bound(m,r)for r,v in enumerate(q))
            self.assertLess(low_filter_volume(m,p),independent)

    def test_joint_positive_weights_and_refinement(self):
        for kind in ('scalar','channel'):
            m,p=example_filter(kind)
            a=phase_weights(m,p,32);b=phase_weights(m,p,64)
            for field in ('volume','tree','imaginary','imaginary_squared'):
                self.assertGreater(getattr(b,field),0)
                self.assertLessEqual(getattr(b,field),getattr(a,field))

    def test_known_imaginary_square_does_not_consume_channel_margin(self):
        for row in report()['joint_phase_requirements']:
            if row['kind']=='channel':
                self.assertLess(F(row['leading_imaginary_squared_bound_over_quarter_margin']),F(1,10000))
                self.assertTrue(row['illustrative_joint_requirement']['within_quarter_margin'])
                self.assertFalse(row['illustrative_joint_requirement']['bounds_proved_for_actual_QFT'])

    def test_phase_budget_monotonicity_and_negative_rejection(self):
        m,p=example_filter();w=phase_weights(m,p,32)
        a=joint_phase_penalty(w,F(0),F(0));b=joint_phase_penalty(w,F(1,10**6),F(1,10**5))
        self.assertLess(a,b)
        with self.assertRaises(ValueError):joint_phase_penalty(w,F(-1),F(0))
        with self.assertRaises(ValueError):phase_budget(m,p,F(0),F(-1))

    def test_report_does_not_claim_real_or_full_amplitude_completion(self):
        state=report()['physical_status']
        self.assertTrue(state['leading_imaginary_one_loop_amplitude_calculated'])
        for key in ('real_one_loop_amplitude_calculated','exact_real_remainder_bound_proved',
                    'higher_imaginary_remainder_bound_proved','full_QFT_band_certificate','real_CERN_data'):
            self.assertFalse(state[key])

    def test_invalid_domains_and_types(self):
        model=benchmark_model()
        for bad in (True,0.25,F(-1),F(3,4)):
            with self.assertRaises(ValueError):kinematics(model,bad)
        for bad in (True,1.0,-1,33):
            with self.assertRaises(ValueError):angular_polynomial(model,F(1,2),bad)
        with self.assertRaises(ValueError):absorptive_amplitude(model,F(1,2),F(2))
        with self.assertRaises(ValueError):projected_tree_cap(model,(F(0),F(0)))
        with self.assertRaises(ValueError):sqrt_bounds(F(-1))
        with self.assertRaises(ValueError):phase_weights(model,Filter(F(1),F(1,2),(),(F(1),F(0))))
        with self.assertRaises(ValueError):phase_weights(model,example_filter()[1],True)


if __name__=='__main__':unittest.main()
