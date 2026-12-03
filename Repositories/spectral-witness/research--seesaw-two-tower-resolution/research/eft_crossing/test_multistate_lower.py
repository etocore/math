"""Exact regressions supplement, rather than replace, MULTISTATE_LOWER_BOUND.md."""
import random
import unittest
from fractions import Fraction as F

import multistate_lower as m


class MultistateLowerTests(unittest.TestCase):
    def test_channel_isolates_each_baseline_atom(self):
        for k in range(2,8):
            h,kap=F(1,8*k),F(1,7)
            atoms=m.interlacing(k,h,kap,1)
            for i,f in enumerate(m.filters(k,h,kap,"channel")):
                p,_=m.localized(f.center,f.half_width,f.zeros)
                for j,(x,w,v) in enumerate(atoms):
                    overlap=sum(a*b for a,b in zip(f.direction,v))
                    self.assertEqual(m.evaluate(p,x)*overlap**2,kap**2 if i==j else 0)

    def test_scalar_isolates_each_baseline_atom(self):
        for k in range(2,8):
            h=F(1,8*k)
            for i,f in enumerate(m.filters(k,h,F(0),"scalar")):
                p,_=m.localized(f.center,f.half_width,f.zeros)
                for j,z in enumerate(m.nodes(k)):
                    self.assertEqual(m.evaluate(p,F(1,2)+h*z),int(i==j))

    def test_polynomial_degree_matches_available_data(self):
        for k in range(2,9):
            for kind,degree in (("scalar",2*k),("channel",2*k-2)):
                for f in m.filters(k,F(1,8*k),F(1,8),kind):
                    p,_=m.localized(f.center,f.half_width,f.zeros)
                    self.assertEqual(len(p)-1,degree)

    def test_uniform_raw_coefficient_costs(self):
        for k in range(2,8):
            ds,dc,ck=m.constants(k)
            self.assertGreater(ck,0)
            for den in (4*k,16*k,128*k):
                h=F(1,den)
                for kind,dd,deg in (("scalar",ds,2*k),("channel",dc,2*k-2)):
                    for i,f in enumerate(m.filters(k,h,F(1,4),kind)):
                        p,_=m.localized(f.center,f.half_width,f.zeros)
                        norm2=sum(u*u for u in f.direction)
                        self.assertLessEqual(sum(abs(q) for q in p)*norm2*h**deg,dd[i])

    def test_three_state_explicit_constants(self):
        ds,dc,ck=m.constants(3)
        for actual,bound in zip(ds,(1,3,1)):self.assertLess(actual,bound)
        for actual,bound in zip(dc,(1,2,1)):self.assertLess(actual,bound)
        self.assertGreater(ck,F(1,32))

    def test_general_lower_bound_both_regimes_and_zero_channel(self):
        for k in range(2,7):
            h=F(1,8*k); _,_,ck=m.constants(k)
            for kap in (F(0),h/100,h,F(1,4)):
                eps=ck*h**(2*k-2)*(h*h+kap*kap)
                y=m.contract(m.moment_entries(m.interlacing(k,h,kap,1),2*k),k)
                errors={r:eps for r,_ in y}
                kind="scalar" if h>=kap else "channel"
                for f in m.filters(k,h,kap,kind):
                    self.assertGreater(m.band_bound(y,errors,f).trace_lower,0)

    def test_upper_countermodel_exact_errors(self):
        for k in range(2,7):
            h,kap=F(1,8*k),F(1,13)
            odd=m.interlacing(k,h,kap,1);even=m.interlacing(k,h,kap,0)
            old=m.moment_entries(odd,2*k);new=m.moment_entries(even,2*k)
            for r in range(2*k-2):
                for t in ("11","12","22"):self.assertEqual(old[r,t],new[r,t])
            self.assertEqual(new[2*k-2,"22"]-old[2*k-2,"22"],m.A(k)*kap**2*h**(2*k-2))
            self.assertEqual(new[2*k-1,"11"],old[2*k-1,"11"])
            self.assertEqual(new[2*k,"11"]-old[2*k,"11"],m.A(k)*h**(2*k))
            budget=m.A(k)*h**(2*k-2)*max(h*h,kap*kap)
            y=m.contract(old,k);errors={r:budget for r,_ in y}
            self.assertTrue(m.compatible(y,errors,even))
            self.assertFalse(m.compatible(y,{r:budget/2 for r,_ in y},even))
            for z in m.nodes(k):self.assertEqual(m.band_trace(even,F(1,2)+h*z,h/2),0)

    def test_missing_fifth_exact_zero_channel_counterexample(self):
        for h in (F(1,12),F(1,32),F(1,1000)):
            odd=m.interlacing(3,h,F(0),1);alt=m.missing_fifth_model(h,F(0))
            y=m.contract(m.moment_entries(odd,6),3,completed=False)
            self.assertTrue(m.compatible(y,{r:F(0) for r,_ in y},alt))
            for z in m.nodes(3):self.assertEqual(m.band_trace(alt,F(1,2)+h*z,h/2),0)
            self.assertEqual(sum(w for x,w,v in alt),1)
            self.assertTrue(all(w>0 for x,w,v in alt))

    def test_missing_fifth_exact_nonzero_channel_residuals(self):
        d=F(2805,512)
        for h in (F(1,12),F(1,32),F(1,100)):
            for kap in (F(0),h/100,F(1,4)):
                a=m.moment_entries(m.interlacing(3,h,kap,1),6)
                b=m.moment_entries(m.missing_fifth_model(h,kap),6)
                self.assertEqual(b[5,"11"]-a[5,"11"],-d*h**6)
                self.assertEqual(b[6,"11"],a[6,"11"])
                self.assertEqual(b[3,"22"]-a[3,"22"],-d*kap**2*h**4)
                self.assertEqual(b[4,"12"]-a[4,"12"],-d*kap*h**5)
                self.assertEqual(b[4,"22"]-a[4,"22"],d*kap**2*h**4)
                y=m.contract(a,3,completed=False)
                budget=d*(kap**2*h**4+kap*h**5)
                self.assertTrue(m.compatible(y,{r:budget for r,_ in y},m.missing_fifth_model(h,kap)))

    def test_missing_fifth_cannot_be_silently_filled(self):
        h=F(1,32);a=m.moment_entries(m.interlacing(3,h,F(0),1),6)
        y=m.contract(a,3,completed=False)
        for f in m.filters(3,h,F(0),"scalar"):
            with self.assertRaisesRegex(ValueError,"unmeasured"):
                m.band_bound(y,{r:F(0) for r in range(7)},f)

    def test_extra_fifth_excludes_zero_noise_counterexample(self):
        h=F(1,32);a=m.moment_entries(m.interlacing(3,h,F(0),1),6)
        y=m.contract(a,3,completed=True)
        self.assertFalse(m.compatible(y,{r:F(0) for r,_ in y},m.missing_fifth_model(h,F(0))))

    def test_general_localization_controls_unknown_atom_counts(self):
        rng=random.Random(7381)
        for case in range(180):
            a=F(rng.randrange(2,19),20);d=F(1,40)
            zeros=tuple(F(j,20) for j in range(1,20) if F(j,20)!=a)[:case%4]
            u=(F(rng.randrange(1,8),5),F(rng.randrange(-7,8),5))
            f=m.Filter(a,d,zeros,u)
            p,_=m.localized(a,d,zeros);degree=len(p)-1
            atoms=[(F(rng.randrange(0,101),100),F(rng.randrange(1,9),20),
                    (F(rng.randrange(-5,6),5),F(rng.randrange(-5,6),5)))for _ in range(1+case%11)]
            truth=m.moment_entries(atoms,degree);eps=F(1,100000)
            y=dict(truth)
            for r in range(degree+1):
                for t in ("11","12","22"):
                    y[r,t]+=eps*F(rng.randrange(-2,3),8)
            errors={r:eps for r in range(degree+1)}
            self.assertTrue(m.compatible(y,errors,atoms))
            self.assertLessEqual(m.band_bound(y,errors,f).trace_lower,m.band_trace(atoms,a,d))

    def test_closed_band_endpoints_count_as_occupied(self):
        a,d=F(1,2),F(1,8)
        atoms=[(a-d,F(1),(F(1),F(0)))]
        self.assertEqual(m.band_trace(atoms,a,d),1)
        p,_=m.localized(a,d,[])
        self.assertEqual(m.evaluate(p,a-d),0)
        self.assertEqual(m.evaluate(p,a+d),0)

    def test_localization_sign_regression(self):
        # Finite regression only; the global sign proof is factorized in the note.
        f=m.filters(3,F(1,32),F(1,8),"channel")[0]
        p,cap=m.localized(f.center,f.half_width,f.zeros)
        for j in range(-100,201):
            x=F(j,100);v=m.evaluate(p,x)
            self.assertLessEqual(v,cap if abs(x-f.center)<=f.half_width else 0)

    def test_forged_bound_and_understated_budget_rejected(self):
        h=F(1,32);a=m.moment_entries(m.interlacing(3,h,F(0),1),6)
        y=m.contract(a,3);e={r:F(1,10**12)for r,_ in y}
        f=m.filters(3,h,F(0),"scalar")[0];b=m.band_bound(y,e,f)
        self.assertTrue(m.accepted_claim(y,e,f,b.trace_lower))
        self.assertFalse(m.accepted_claim(y,e,f,b.trace_lower+F(1,10**20)))
        altered=dict(y);altered[0,"11"]+=1
        self.assertFalse(m.compatible(altered,e,m.interlacing(3,h,F(0),1)))

    def test_parameter_and_type_guards(self):
        for k in (0,1,True,2.0):
            with self.assertRaises(ValueError):m.nodes(k)
        for x in (True,False,0.5,"1/2"):
            with self.assertRaises(ValueError):m.rational(x)
        with self.assertRaises(ValueError):m.localized(F(1,2),F(0),[])
        with self.assertRaises(ValueError):m.localized(F(1,2),F(1,8),[F(1,2)])
        with self.assertRaises(ValueError):m.filters(3,F(1),F(1,8),"scalar")
        with self.assertRaises(ValueError):m.band_bound({}, {},m.Filter(F(1,2),F(1,8),(),(F(0),F(0))))
        with self.assertRaises(ValueError):m.band_bound({(r,"11"):F(1)for r in range(3)},
            {r:F(-1)for r in range(3)},m.Filter(F(1,2),F(1,8),(),(F(1),F(0))))

    def test_direction_rescaling_is_invariant(self):
        h=F(1,32);kap=F(1,8);y=m.contract(m.moment_entries(m.interlacing(3,h,kap,1),6),3)
        errors={r:F(1,10**15)for r,_ in y}
        for f in m.filters(3,h,kap,"channel"):
            g=m.Filter(f.center,f.half_width,f.zeros,tuple(7*x for x in f.direction))
            self.assertEqual(m.band_bound(y,errors,f).trace_lower,m.band_bound(y,errors,g).trace_lower)

    def test_noisy_three_state_theorem_replay(self):
        h=F(1,32)
        for kap in (F(0),F(1,1024),F(1,8)):
            atoms=m.interlacing(3,h,kap,1)
            eps=h**4*(h*h+kap*kap)/4096
            y=m.contract(m.moment_entries(atoms,6),3)
            for j,key in enumerate(y):y[key]+=((-1)**j)*eps/8
            e={r:eps for r,_ in y}
            self.assertTrue(m.compatible(y,e,atoms))
            kind="scalar"if h>=kap else "channel"
            for f in m.filters(3,h,kap,kind):self.assertGreater(m.band_bound(y,e,f).trace_lower,0)

    def test_angular_corollary_uniform_constants(self):
        # Newton coefficient bound for degree-five Hermite interpolation of -sqrt.
        b=F(1);choose=F(1)
        for j in range(1,6):
            choose*= (F(1,2)-(j-1))/j
            b+=abs(choose)*5**j
        self.assertLess(b,125)
        # Leading scalar filter coefficient <=1/4, remainder bound 21/1024.
        self.assertLess(1+F(1,4)*F(1024,21)*(b+1),1600)
        self.assertLess(F(1600,16384),F(3,16))


if __name__=="__main__":unittest.main()
