"""Finite exact controls for the dispersive bridge, not axiomatic QFT proofs."""
from fractions import Fraction as Q
import random
import unittest
from dispersion import (gram,outer,quadratic,partial_crossing,spectator_block,
    cut_kernel,pole_amplitude,pole_moment,support_endpoint,uniform_continuum,
    subtract_ir,threshold_tree_factor,rational)
from run_dispersion import run


class DispersionTests(unittest.TestCase):
    def test_common_spectator_crossing_is_identity(self):
        n=3
        a=[[Q(9*i+j) for j in range(9)] for i in range(9)]
        block=spectator_block(a,n,0,[1,2])
        self.assertEqual(spectator_block(partial_crossing(a,n,1),n,0,[1,2]),block)

    def test_other_leg_is_transpose_on_block(self):
        a=[[Q(9*i+j) for j in range(9)] for i in range(9)]
        block=spectator_block(a,3,0,[1,2])
        trans=spectator_block(partial_crossing(a,3,2),3,0,[1,2])
        self.assertEqual(trans,[list(row) for row in zip(*block)])

    def test_crossings_are_involutions(self):
        a=[[Q(4*i+j) for j in range(4)] for i in range(4)]
        for leg in (1,2):
            self.assertEqual(partial_crossing(partial_crossing(a,2,leg),2,leg),a)

    def test_global_crossing_need_not_preserve_psd(self):
        a=outer([1,0,0,1])
        v=[0,1,-1,0]
        self.assertEqual(quadratic(a,v),0)
        for leg in (1,2):
            crossed=partial_crossing(a,2,leg)
            self.assertEqual(quadratic(crossed,v),-2)
            total=[[a[i][j]+crossed[i][j] for j in range(4)] for i in range(4)]
            self.assertEqual(quadratic(total,v),-2)

    def test_optical_gram_allows_negative_off_diagonal(self):
        g=gram([[1,-2],[2,-1]])
        self.assertLess(g[0][1],0)
        self.assertGreaterEqual(g[0][0]*g[1][1]-g[0][1]**2,0)

    def test_optical_gram_random_controls(self):
        rng=random.Random(826)
        for _ in range(100):
            rows=[[Q(rng.randint(-9,9),7) for _ in range(3)]
                  for _ in range(rng.randint(1,8))]
            v=[Q(rng.randint(-5,5),3) for _ in range(3)]
            expected=sum(sum(x*y for x,y in zip(row,v))**2 for row in rows)
            self.assertEqual(quadratic(gram(rows),v),expected)
            self.assertGreaterEqual(expected,0)

    def test_real_part_of_complex_gram(self):
        # Real part of complex X^dagger X = Re(X)^T Re(X)+Im(X)^T Im(X).
        re=gram([[1,2],[-3,4]]); im=gram([[2,-5],[1,1]])
        total=[[re[i][j]+im[i][j] for j in range(2)] for i in range(2)]
        for v in ([1,0],[0,1],[2,-3]):
            self.assertGreaterEqual(quadratic(total,v),0)

    def test_two_cut_kernel_matches_even_pole(self):
        for om in (Q(1),Q(5,3),Q(9,2)):
            for nu in (Q(0),Q(1,5),Q(-2,5)):
                self.assertEqual(cut_kernel(om,nu),pole_amplitude(om,nu))
                self.assertEqual(cut_kernel(om,nu),2*nu**2/(om*(om**2-nu**2)))

    def test_tree_moment_normalization(self):
        delta,g2,ls=Q(7,4),Q(2,9),Q(3,5)
        x=(ls/delta)**2; w=ls**2*g2/delta**3
        for r in range(8):
            self.assertEqual(pole_moment(delta,g2,ls,r),w*x**r)

    def test_high_energy_cut_split_additivity(self):
        atoms=[(Q(3,4),Q(2,7)),(Q(1),Q(3,8)),(Q(5,2),Q(1,9))]
        for r in range(7):
            full=sum(pole_moment(om,g,1,r) for om,g in atoms)
            low=sum(pole_moment(om,g,1,r) for om,g in atoms if om<1)
            high=sum(pole_moment(om,g,1,r) for om,g in atoms if om>=1)
            self.assertEqual(full-low,high)

    def test_light_cut_changes_support_scale(self):
        self.assertEqual(support_endpoint(1,Q(1,2)),4)
        self.assertEqual(support_endpoint(Q(1,2),Q(1,2)),1)
        self.assertEqual(support_endpoint(1,1),1)

    def test_threshold_amplitude_nonzero_with_common_zero_constant(self):
        for ms in (Q(1,8),Q(1,4)):
            for delta in (Q(1),Q(2),Q(5)):
                fac=threshold_tree_factor(delta,ms)
                self.assertEqual(fac,pole_amplitude(delta,2*ms))
                self.assertGreater(fac,0)

    def test_continuous_spectrum_moments(self):
        c=uniform_continuum(1,4,Q(1,100),(1,Q(1,3)),6)
        for r in range(7):
            a=Q(4**(r+1)-1,100*(r+1))
            self.assertEqual(c[r,'11'],a)
            self.assertEqual(c[r,'12'],a/3)
            self.assertEqual(c[r,'22'],a/9)

    def test_ir_subtraction_accumulates_error(self):
        obs={(0,'11'):Q(7,5)}; ir={(0,'11'):Q(2,5)}
        values,errors=subtract_ir(obs,ir,{0:Q(1,100)},{0:Q(1,200)})
        self.assertEqual(values[0,'11'],1)
        self.assertEqual(errors[0],Q(3,200))

    def test_ir_missing_error_rejected(self):
        with self.assertRaises(ValueError):
            subtract_ir({(0,'11'):Q(1)},{(0,'11'):Q(0)},{0:Q(1,100)},{})

    def test_ir_missing_entry_rejected(self):
        with self.assertRaises(ValueError):
            subtract_ir({(0,'11'):Q(1)},{},{0:Q(1,100)},{0:Q(0)})

    def test_no_psd_clipping_of_subtracted_observations(self):
        values,_=subtract_ir({(0,'11'):Q(0)},{(0,'11'):Q(1)},
                            {0:Q(1)},{0:Q(1)})
        self.assertEqual(values[0,'11'],-1)

    def test_invalid_domains_and_types_rejected(self):
        for value in (True,0.25,'1/4'):
            with self.assertRaises(ValueError): rational(value)
        for action in (lambda:cut_kernel(1,1),lambda:support_endpoint(1,0),
                       lambda:partial_crossing([[1]],1,3),
                       lambda:uniform_continuum(1,4,-1,(1,0),1),
                       lambda:pole_moment(1,1,1,-1),
                       lambda:threshold_tree_factor(1,Q(1,2))):
            with self.assertRaises(ValueError): action()

    def test_negative_error_rejected(self):
        with self.assertRaises(ValueError):
            subtract_ir({(0,'11'):Q(0)},{(0,'11'):Q(0)},
                        {0:Q(1)},{0:Q(-1)})

    def test_synthetic_continuum_replay(self):
        data=run()
        self.assertEqual(data['full_x_support_endpoint'],'4')
        self.assertTrue(all(Q(x)>0 for x in data['residual_filter_bounds']))
        self.assertTrue(all(Q(x)<0 for x in data['unsubtracted_filter_bounds']))
        self.assertEqual(Q(data['combined_error_per_order']),Q(1,5*10**12))

if __name__=='__main__': unittest.main()
