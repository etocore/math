"""Exact regression tests. Written proofs, not this finite suite, establish theorems."""
import random
import unittest
from fractions import Fraction as Q
from matching import (Atom, ZERO, angular_scalar_bounds, angular_witness, baseline,
    bernstein_coefficients, compose_affine, five_state, hermite_minus_sqrt,
    moments, norm_at_most, padd, peval, plus, pmul, psd, pscale, rank_one,
    raw_derivative_coefficient, remainder_bound, scale, sqrt_bounds,
    three_state, tree_amplitude, uv_atom, verify_hermite_residual,
    witness_value_bound)


class MatchingTests(unittest.TestCase):
    def setUp(self):
        self.heavy=[(Q(3,2),(Q(1,10),Q(-1,20))),
                    (Q(5,2),(Q(1,30),Q(1,12)))]

    def test_crossing_exact(self):
        for n in [Q(0),Q(1,7),Q(-2,9)]:
            for t in [Q(0),Q(-1,10),Q(1,13)]:
                self.assertEqual(tree_amplitude(n,t,self.heavy),tree_amplitude(-n,t,self.heavy))

    def test_common_constant_contact(self):
        K0=(Q(1,17),Q(1,101),Q(1,19))
        for hs in [self.heavy,self.heavy[:1],[]]:
            self.assertEqual(tree_amplitude(Q(0),Q(0),hs,K0),scale(-2,K0))

    def test_stable_square_completion_matrix(self):
        for m2 in [Q(1,100),Q(1,50),Q(1,10)]:
            remainder=ZERO
            for delta,g in self.heavy:
                self.assertGreater(delta,2*m2)
                remainder=plus(remainder,scale(1/delta-1/(delta+2*m2),rank_one(Q(1),*g)))
            self.assertTrue(psd(remainder))

    def test_forward_normalization(self):
        for ref in [Q(1),Q(1,2)]:
            atoms=[uv_atom(d,g,ref) for d,g in self.heavy]
            C=moments(atoms,5)
            for r in range(5):
                self.assertEqual(C[r],scale(ref**(4*r+4)/2,raw_derivative_coefficient(2*r+2,0,self.heavy)))

    def test_odd_forward_powers_vanish(self):
        for r in [1,3,5,7,9]:
            self.assertEqual(raw_derivative_coefficient(r,0,self.heavy),ZERO)

    def test_mixed_t_matching(self):
        for r in range(4):
            rhs=ZERO
            for d,g in self.heavy:
                atom=uv_atom(d,g)
                rhs=plus(rhs,scale(atom.x**r/d,atom.w))
            got=scale(-Q(1,2*r+3),raw_derivative_coefficient(2*r+2,1,self.heavy))
            self.assertEqual(got,rhs)

    def test_resolvent_from_full_tree(self):
        atoms=[uv_atom(d,g) for d,g in self.heavy]
        for n in [Q(1,10),Q(1,3),Q(2,5)]:
            full=scale(1/(2*n*n),tree_amplitude(n,Q(0),self.heavy))
            moment=ZERO
            for a in atoms: moment=plus(moment,scale(1/(1-n*n*a.x),a.w))
            self.assertEqual(full,moment)

    def test_forward_remainder(self):
        atoms=[uv_atom(d,g) for d,g in self.heavy]; C=moments(atoms,6)
        for z in [Q(1,10),Q(1,3),Q(3,4)]:
            exact=ZERO
            for a in atoms: exact=plus(exact,scale(1/(1-z*a.x),a.w))
            for K in range(5):
                trunc=ZERO
                for r in range(K+1): trunc=plus(trunc,scale(z**r,C[r]))
                self.assertTrue(norm_at_most(plus(exact,scale(-1,trunc)),remainder_bound(C[0],z,K)))

    def test_bad_domain_rejected(self):
        for d in [Q(0),Q(-1)]:
            with self.assertRaises(ValueError): uv_atom(d,(Q(1),Q(0)))
        with self.assertRaises(ValueError): uv_atom(Q(1,2),(Q(1),Q(0)))
        with self.assertRaises(ValueError): remainder_bound((Q(1),Q(0),Q(1)),Q(1),3)
        with self.assertRaises(ValueError): tree_amplitude(Q(3,2),Q(0),self.heavy)

    def test_five_countermodel_general_residuals(self):
        for h in [Q(1,4),Q(1,8),Q(1,20),Q(1,10000)]:
            for k in [Q(0),Q(1,4),Q(1,100),Q(1,10**8)]:
                a,b=Q(8,5)*h,Q(12,25)
                D=4*k*k*(a*a-h*h)*(b*b-h*h)/(b*b-a*a)**2
                C,Cp=moments(baseline(h,k),4),moments(five_state(h,k),4)
                factors=[Q(1),Q(1,2),Q(1,4)+(a*a+b*b)/2,Q(1,8)+3*(a*a+b*b)/4]
                for j in range(4):
                    self.assertEqual(plus(Cp[j],scale(-1,C[j])),(Q(0),Q(0),factors[j]*D))
                self.assertLessEqual(D,256*h*h*k*k)
                for x in five_state(h,k):
                    self.assertGreater(abs(x.x-Q(1,2)-h),h/2)
                    self.assertGreater(abs(x.x-Q(1,2)+h),h/2)

    def test_sqrt_enclosures(self):
        for x in [Q(0),Q(1),Q(400,841),Q(441,841),Q(1,50),Q(49,50)]:
            lo,hi=sqrt_bounds(x)
            self.assertLessEqual(lo*lo,x); self.assertGreaterEqual(hi*hi,x)

    def test_hermite_values_and_slopes(self):
        for a,b in [(Q(20,29),Q(21,29)),(Q(119,169),Q(120,169)),(Q(1,2),Q(4,5))]:
            H=hermite_minus_sqrt(a,b); Hp=[(j+1)*H[j+1] for j in range(3)]
            for x in [a,b]:
                self.assertEqual(peval(H,x*x),-x)
                self.assertEqual(peval(Hp,x*x),-1/(2*x))

    def test_global_residual_factor_certificates(self):
        for a,b in [(Q(20,29),Q(21,29)),(Q(119,169),Q(120,169)),(Q(1,2),Q(4,5))]:
            self.assertTrue(verify_hermite_residual(a,b))

    def test_witness_node_values(self):
        a,b=Q(20,29),Q(21,29)
        for side in [-1,1]:
            coeff,k=angular_witness(a,b,side)
            self.assertEqual(peval(coeff,a*a)+k*a,Q(side==-1))
            self.assertEqual(peval(coeff,b*b)+k*b,Q(side==1))

    def test_pointwise_regression_for_square_rational_nodes(self):
        a,b=Q(20,29),Q(21,29); h=(b*b-a*a)/2
        for side in [-1,1]:
            q,k=angular_witness(a,b,side);center=Q(1,2)+side*h
            for i in range(201):
                y=Q(i,200); x=y*y
                self.assertLessEqual(peval(q,x)+k*y,Q(abs(x-center)<=h/2))

    def test_uniform_witness_coefficient_budget(self):
        for a,b in [(Q(20,29),Q(21,29)),(Q(119,169),Q(120,169))]:
            h=(b*b-a*a)/2
            for side in [-1,1]:
                q,k=angular_witness(a,b,side)
                self.assertLess((sum(map(abs,q))+abs(k))*h**4,1800)

    def test_three_state_upper_bound_for_extra_moment(self):
        for h in [Q(1,8),Q(1,20),Q(1,100),Q(1,10000)]:
            for k in [Q(0),Q(1,10),Q(1,10**6)]:
                base,alt=baseline(h,k),three_state(h,k); C,Cp=moments(base,4),moments(alt,4)
                E=15*h*h*(h*h+k*k)
                for x,y in zip(C,Cp): self.assertTrue(norm_at_most(plus(x,scale(-1,y)),E))
                bl,bu=angular_scalar_bounds(base);al,au=angular_scalar_bounds(alt)
                self.assertLessEqual(max(abs(al-bu),abs(au-bl)),E)

    def test_positive_band_bound_with_noisy_input(self):
        a,b=Q(20,29),Q(21,29);h=(b*b-a*a)/2;k=Q(1,10**6);e=Q(1,10**11)
        C=moments(baseline(h,k),4)
        obs=[plus(x,(e/100,-e/100,e/100)) for x in C]
        angular=(a+b)/2+e/100
        alt=moments(five_state(h,k),4)
        for x,y in zip(obs,alt): self.assertTrue(norm_at_most(plus(x,scale(-1,y)),e))
        for side in [-1,1]:
            q,g=angular_witness(a,b,side)
            L=witness_value_bound(q,g,obs,angular,[e]*4,e)
            U=obs[0][0]+e
            self.assertGreater(L/U,Q(49,100))

    def test_unknown_state_count_controls(self):
        rng=random.Random(1840926); a,b=Q(20,29),Q(21,29);h=(b*b-a*a)/2;e=Q(1,10**12)
        for case in range(80):
            atoms=[Atom(Q(rng.randrange(1,40),40)**2,
                        rank_one(Q(rng.randrange(1,20),40),Q(1),Q(rng.randrange(-8,9),10)))
                   for _ in range(1+case%10)]
            C=moments(atoms,4); obs=[plus(x,(e/10,Q(0),-e/10)) for x in C]
            angle=sum((Q(isqrt_fraction_square(a.x))*a.w[0] for a in atoms),Q(0))
            for side in [-1,1]:
                q,g=angular_witness(Q(20,29),Q(21,29),side)
                L=witness_value_bound(q,g,obs,angle+e/20,[e]*4,e)
                true=sum((a.w[0] for a in atoms if abs(a.x-Q(1,2)-side*h)<=h/2),Q(0))
                self.assertLessEqual(L,true)

    def test_missing_or_bad_measurement_guards(self):
        a,b=Q(20,29),Q(21,29);q,g=angular_witness(a,b,1)
        with self.assertRaises(ValueError): witness_value_bound(q,g,[ZERO]*3,Q(0),[Q(0)]*3,Q(0))
        with self.assertRaises(ValueError): witness_value_bound(q,g,[ZERO]*4,Q(0),[Q(0)]*4,Q(-1))
        with self.assertRaises(ValueError): angular_witness(a,b,0)
        with self.assertRaises(ValueError): angular_witness(Q(1,2),Q(3,4),1)


def isqrt_fraction_square(x):
    from math import isqrt
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    if a*a!=x.numerator or b*b!=x.denominator: raise ValueError('not a rational square')
    return Q(a,b)


if __name__=='__main__': unittest.main()
