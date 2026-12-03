import random
import unittest
from dataclasses import replace
from fractions import Fraction as F
from paired_phase import *


def circle(t):
    return ((1-t*t)/(1+t*t),2*t/(1+t*t))


def interval_towers(atoms):
    """Independent interval sums for irrational square roots in the upper example."""
    B={n:F(0)for n in range(3)}; A={n:[[F(0),F(0)],[F(0),F(0)]] for n in (1,2)}
    for x,r,p in atoms:
        lo,hi=sqrt_bounds(x,160)
        assert 0<x<=1 and r>=0 and norm2(p)==1
        for n in B:B[n]+=r*x**n
        for n in A:
            for j in range(2):
                k=r*x**(n-1)*p[j];ll,uu=(k*lo,k*hi)if k>=0 else(k*hi,k*lo)
                A[n][j][0]+=ll;A[n][j][1]+=uu
    return B,A


class PairedPhaseTests(unittest.TestCase):
    def setUp(self):
        self.ref=baseline(F(1,2048));self.B,self.A=moments(self.ref)
        self.w=propose(self.ref[0].root,self.ref[1].root,self.ref[0].phase,self.ref[1].phase)

    def test_all_phase_exact_annihilator(self):
        rng=random.Random(7821)
        for _ in range(100):
            p,q=circle(F(rng.randrange(-30,31),17)),circle(F(rng.randrange(-30,31),19))
            ss=[State(F(20,29),F(1,2),p),State(F(21,29),F(1,2),q)]
            B,A=moments(ss);w=propose(ss[0].root,ss[1].root,p,q)
            self.assertEqual(residual(B,A,w),0)
            for x in (F(1,7),F(2,5),F(1)):
                self.assertEqual(norm2(za((x,F(0)),zs(-1,w.d)))-norm2(w.beta)*x,
                                 (x-w.left)*(x-w.right))

    def test_observable_residual_equals_positive_sum(self):
        ss=[State(F(2,9),F(2,3),circle(F(1,3))),State(F(7,8),F(5,7),circle(F(-2,3)))]
        B,A=moments(ss)
        direct=sum(st.weight*norm2(za(za((st.root**2,F(0)),zs(-1,self.w.d)),
                                    zs(-st.root,zm(self.w.beta,st.phase))))for st in ss)
        self.assertEqual(residual(B,A,self.w),direct)
        self.assertGreater(direct,0)

    def test_global_phase_and_norm_invariance(self):
        rot=circle(F(2,7));ss=[replace(st,phase=zm(rot,st.phase))for st in self.ref]
        B,A=moments(ss);w=propose(ss[0].root,ss[1].root,ss[0].phase,ss[1].phase)
        e={n:F(1,10**12)for n in range(3)}
        self.assertEqual(w.d,self.w.d)
        self.assertEqual(norm2(w.beta),norm2(self.w.beta))
        for side in (0,1):
            self.assertEqual(band_bound(B,A,e,e,w,side),band_bound(self.B,self.A,e,e,self.w,side))

    def test_global_pointwise_inequality(self):
        rng=random.Random(177)
        for _ in range(500):
            st=State(F(rng.randint(1,1000),1000),F(1),circle(F(rng.randint(-40,40),31)))
            for side in (0,1):
                a=self.w.left if side==0 else self.w.right;d=(self.w.right-self.w.left)/4
                cap=F(25,16)if abs(st.root**2-a)<=d else F(0)
                self.assertLessEqual(point_score(st,self.w,side),cap)

    def test_noisy_unknown_order_controls(self):
        rng=random.Random(20917)
        for _ in range(180):
            ss=[State(F(rng.randint(1,100),100),F(rng.randint(0,20),31),circle(F(rng.randint(-9,9),7)))
                for j in range(rng.randint(1,10))]
            B,A=moments(ss);err={n:F(rng.randint(1,9),10**9)for n in range(3)}
            BB={n:B[n]+(-1)**n*err[n]/2 for n in B if n<=2}
            AA={n:za(A[n],zs(err[n]/2,circle(F(3,5))))for n in (1,2)}
            for side in (0,1):
                r=band_bound(BB,AA,err,err,self.w,side)
                true=sum(st.weight for st in ss if r.left<=st.root**2<=r.right)
                self.assertLessEqual(r.lower,true)

    def test_uniform_lower_budget_including_opposite_phases(self):
        families=[baseline(v)for v in (F(0),F(1,100000),F(1,2048),F(1,4))]
        families.append([State(F(20,29),F(1,2),(F(-1),F(0))),State(F(21,29),F(1,2),ONE)])
        for ss in families:
            B,A=moments(ss);w=propose(ss[0].root,ss[1].root,ss[0].phase,ss[1].phase)
            e=scale_parameter(ss)/1728
            # Use half for a nonzero observation perturbation, leaving half for compatibility.
            BB={n:B[n]+(-1)**n*e/2 for n in range(3)}
            AA={n:za(A[n],zs(e/2,circle(F(1,3))))for n in (1,2)}
            for side in (0,1):
                # Data and the exact baseline are within e/2; any compatible hidden model
                # with this same e/2 budget is within e of the baseline (the theorem).
                ans=band_bound(BB,AA,{n:e/2 for n in range(3)},{1:e/2,2:e/2},w,side)
                self.assertGreaterEqual(ans.lower,F(4,25))

    def test_uniform_cost_constants(self):
        for v in (F(0),F(1,2048),F(1,4),F(1,3)):
            ss=baseline(v);w=propose(ss[0].root,ss[1].root,ss[0].phase,ss[1].phase)
            v2=norm2(w.beta);h=(w.right-w.left)/2
            cost=1+abs(v2-2*w.d[0])+norm2(w.d)+2*modulus_upper(w.beta)*(1+modulus_upper(w.d))
            self.assertLess(cost,9)
            self.assertLessEqual(v2,2)
            D=F(1,2)-norm2(moments(ss)[1][1])
            self.assertEqual(v2*D,h*h)

    def test_interlacing_upper_bound_arbitrary_phase(self):
        for h in (F(1,8),F(1,32),F(1,128),F(1,1024)):
            for co,si in (ONE,(F(0),F(1)),circle(F(1,2048)),circle(F(1,3))):
                # 0<=co<=1 ensures the shortest relative phase convention.
                a2,b2=(1+co)/2,(1-co)/2
                base=[(F(1,2)-h,F(1,2),(co,-si)),(F(1,2)+h,F(1,2),(co,si))]
                alt=[]
                for z,w in ((-2,F(1,8)),(0,F(3,4)),(2,F(1,8))):
                    n=a2+b2*z*z
                    alt.append((F(1,2)+z*h,w*n,((a2-b2*z*z)/n,si*z/n)))
                B,A=interval_towers(base);BB,AA=interval_towers(alt)
                self.assertEqual(BB[0],B[0]);self.assertEqual(BB[1],B[1])
                self.assertEqual(BB[2]-B[2],3*b2*h*h)
                S=h*h*(h*h+si*si)
                for n in (1,2):
                    l1=sum(max(abs(AA[n][j][0]-A[n][j][1]),abs(AA[n][j][1]-A[n][j][0]))for j in range(2))
                    self.assertLessEqual(l1,25*S)

    def test_old_prefix_exact_match_and_empty_bands(self):
        ref,alt=old_prefix_alternative();B,A=moments(ref);BB,AA=moments(alt)
        self.assertEqual(B,BB);self.assertEqual(A[1],AA[1]);self.assertNotEqual(A[2],AA[2])
        for st in alt:
            st.validate()
            self.assertTrue(all(abs(st.root**2-r.root**2)>(ref[1].root**2-ref[0].root**2)/4 for r in ref))

    def test_a0_repair_arbitrarily_small_old_data_error(self):
        ref,alt=old_prefix_alternative();B,A=moments(ref)
        previous=F(0)
        for d in (8,12,18,24):
            eps=F(1,10**d);fixed,t,cost=add_a0_repair(ref,alt,eps);BB,AA=moments(fixed)
            self.assertEqual(A[0],AA[0])
            self.assertLessEqual(max(abs(B[n]-BB[n])for n in B),eps)
            self.assertLessEqual(norm2(za(A[1],zs(-1,AA[1]))),eps*eps)
            self.assertGreater(cost/t,previous);previous=cost/t
            self.assertLess(t*t,F(1,1000000))

    def test_a0_tail_collective_coupling_cost(self):
        delta=(F(3,7),F(-5,11));ss=a0_tail(delta,F(1,10**8));B,A=moments(ss)
        y2=sum(st.weight/st.root**2 for st in ss)
        self.assertEqual(A[0],delta)
        self.assertLessEqual(norm2(delta),B[0]*y2)
        self.assertEqual(A[1],zs(F(1,10**16),delta))

    def test_a2_rejects_specific_old_countermodel(self):
        ref,alt=old_prefix_alternative();_,A=moments(ref);_,AA=moments(alt)
        self.assertGreater(norm2(za(AA[2],zs(-1,A[2]))),F(1,10**10))

    def test_missing_a2_and_errors_rejected(self):
        e={n:F(0)for n in range(3)}
        with self.assertRaises(ValueError):band_bound(self.B,{1:self.A[1]},e,e,self.w,0)
        with self.assertRaises(ValueError):band_bound(self.B,self.A,e,{1:F(0)},self.w,0)
        with self.assertRaises(ValueError):band_bound({0:F(1),1:F(1,2)},self.A,e,e,self.w,0)

    def test_forged_radial_identity_rejected(self):
        e={n:F(0)for n in range(3)}
        for w in (replace(self.w,d=za(self.w.d,(F(1,10**20),F(0)))),replace(self.w,beta=zs(F(2),self.w.beta))):
            with self.assertRaises(ValueError):band_bound(self.B,self.A,e,e,w,0)

    def test_overclaimed_lower_bound_rejected(self):
        e={n:F(1,10**12)for n in range(3)}
        result=band_bound(self.B,self.A,e,e,self.w,0)
        self.assertTrue(accepts_claim(self.B,self.A,e,e,self.w,0,result.lower))
        self.assertFalse(accepts_claim(self.B,self.A,e,e,self.w,0,result.lower+F(1,10**30)))

    def test_sqrt_exactness_and_nonsquare_enclosures(self):
        self.assertEqual(sqrt_bounds(F(441,841)),(F(21,29),F(21,29)))
        for x in (F(2),F(1,10000),F(7,17)):
            lo,hi=sqrt_bounds(x);self.assertLessEqual(lo*lo,x);self.assertGreaterEqual(hi*hi,x)

    def test_zero_measure_cannot_give_positive_weight(self):
        B,A=moments([]);e={n:F(0)for n in range(3)}
        for side in (0,1):self.assertEqual(band_bound(B,A,e,e,self.w,side).lower,0)

    def test_equal_mass_phase_defect_is_not_two_band_evidence(self):
        ss=[State(F(1,2),F(1,2),ONE),State(F(1,2),F(1,2),(F(-1),F(0)))]
        B,A=moments(ss);self.assertGreater(B[0]*B[1]-norm2(A[1]),0)
        self.assertEqual(B[0]*B[2]-B[1]**2,0)
        with self.assertRaises(ValueError):propose(ss[0].root,ss[1].root,ss[0].phase,ss[1].phase)

    def test_closed_endpoint_included(self):
        w=propose(F(1,2),F(1),ONE,ONE)
        B,A=moments([State(F(1,4),F(1),ONE)]);e={n:F(0)for n in range(3)}
        ans=band_bound(B,A,e,e,w,0)
        self.assertEqual(ans.left,F(1,16))
        self.assertTrue(ans.left<=F(1,16)<=ans.right)
        self.assertLessEqual(ans.lower,1)

    def test_bad_domains_types_and_negative_errors(self):
        for bad in (0.5,True,'1/2'):
            with self.assertRaises(ValueError):rat(bad)
        for st in (State(F(0),F(1),ONE),State(F(2),F(1),ONE),State(F(1,2),F(-1),ONE),State(F(1,2),F(1),(F(1,2),F(0)))):
            with self.assertRaises(ValueError):moments([st])
        e={n:F(0)for n in range(3)};e[1]=F(-1)
        with self.assertRaises(ValueError):band_bound(self.B,self.A,e,e,self.w,0)
        with self.assertRaises(ValueError):polynomial_coefficients(self.w,True)


if __name__=='__main__':unittest.main()
