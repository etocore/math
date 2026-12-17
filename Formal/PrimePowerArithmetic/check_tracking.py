"""Exact loop identities and regression checks on the archived experiments."""
import ast
from fractions import Fraction as F
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def check():
    # Read just the two constants so CI does not need the scientific stack.
    tree = ast.parse((ROOT/'tracking_flow.py').read_text())
    pairs = {n.targets[0].id:n.value for n in tree.body if isinstance(n,ast.Assign)}
    coeff = ast.literal_eval(pairs['COEFFS'])
    signs = ast.literal_eval(pairs['SIGNS'])
    terms = tuple(enumerate(coeff,1))
    assert sum(coeff)==sum(k*c for k,c in terms)==sum(F(c,k) for k,c in terms)==0
    area = sum(k*c*c for k,c in terms)
    power = sum(c*c for c in coeff)
    assert (area,power)==(380,134)
    # The active carrier has J <= (9/2)^2/4. Check the larger design box.
    assert F(81,16)<7 and 8*sum(map(abs,coeff))**2 < 9*area
    assert signs[8]==signs[4]*2 and signs[12]==signs[4]*3 and sorted(signs)==[1,2,4,8,12]
    for m,S in signs.items():
        assert len(S)==m and set(S)<={-1,1}
        assert sum(sig*F(sig,m) for sig in S)==1
        if m>1:
            assert sum(S)==0
        if m>=4:
            assert sum((2*j+1)*s for j,s in enumerate(S))==0
        for J in (F(0),F(81,16),F(7)):
            squares = [1+J if m==1 else 4+sig*J/m for sig in S]
            assert 0<min(squares)<=max(squares)<=8
            if m>1:
                # Linear clock sensitivity per unit physical slope.
                assert 3*sum(squares)*power/(m*area)==F(402,95)
    ode = json.loads((ROOT/'tracking_ode.json').read_text())
    assert max(ode['maxima'].values()) < 1e-8 and len(ode['additional'])==24
    assert ode['control_off']['identity'] < 1e-8 < ode['control_off']['swap']
    assert max(ode['two_positive_gates'].values()) < 1e-8
    chain = json.loads((ROOT/'tracking_results.json').read_text())
    assert len(chain['rows'])==len(chain['crosscheck'])==38
    assert max(chain['crosscheck']) < 1e-8
    for row in chain['rows']:
        assert row['cases']==18021
        if not any(row[k] for k in ('bias','slope','wobble','cosine','second','third')):
            assert max(row['forward'].values())<1e-8
            assert max(row['undo'].values())<1e-8
        if row['cosine'] and row['loops'] in (4,8):
            assert (row['forward']['wrong_words']==0)==(row['loops']==8)
        if row['loops']==8 and row["slope"]:
            assert row['forward']['wrong_words']==0 and row['undo']['max_clock_momentum']>.1
        if row['loops']==12 and row['second']:
            assert row['forward']['wrong_words']==0
        if row['loops']==12 and row['third']:
            assert row['forward']['wrong_words']>0
    print('Tracking loop identities and archived regressions passed')


if __name__=='__main__':
    check()
