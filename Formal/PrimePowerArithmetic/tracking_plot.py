"""Render the designed path and measured carrier errors without plotting libraries."""
import ast
import json
from cmath import exp
from math import log10, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
tree = ast.parse((ROOT/'tracking_flow.py').read_text())
coeff = next(ast.literal_eval(n.value) for n in tree.body
             if isinstance(n,ast.Assign) and n.targets[0].id=='COEFFS')
data = json.loads((ROOT/'tracking_ode.json').read_text())['differential']
ink,muted,rule = '#142c44','#4f697b','#d6e2e6'
teal,orange = '#007b75','#ba4918'
svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="960" height="394" viewBox="0 0 960 394">',
       '<title>Closed path and swap sensitivity for one to three repeats</title>',
       '<rect width="960" height="394" fill="#fff"/>']


def label(x,y,s,size=15,color=ink,align='start',weight=400):
    svg.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" text-anchor="{align}" '
               f'font-family="Arial, sans-serif" font-weight="{weight}">{s}</text>')


def line(x,y,a,b,color=rule,width=1):
    svg.append(f'<path d="M{x} {y}L{a} {b}" stroke="{color}" stroke-width="{width}"/>')


label(24,35,'One closed path',21,ink,'start',700)
label(24,60,'Relative displacement in units of A',15,muted)
line(350,24,350,364)
x0,y0=165,211
line(24,y0,328,y0)
line(x0,80,x0,339)
points=[]
for i in range(481):
    z=sum(c*exp(-1j*tau*k*i/480) for k,c in enumerate(coeff,1))/sqrt(380)
    points.append(f'{x0+124*z.real:.1f},{y0-124*z.imag:.1f}')
svg.append(f'<polyline points="{" ".join(points)}" stroke="{teal}" stroke-width="2.6" fill="none"/>')
svg.append(f'<circle cx="{x0}" cy="{y0}" r="5" fill="{ink}"/>')
label(172,371,'The dot marks both endpoints.',15,muted,'middle')

label(381,35,'Effect of repeating the four loops',21,ink,'start',700)
label(381,60,'Peak coordinate error for one input at a cosine mismatch of 0.01',15,muted)
for n in range(3,10):
    y=91+(n-3)*37
    line(451,y,925,y)
    label(441,y+5,'1e−'+str(n),14,muted,'end')
for i,m in enumerate((4,8,12)):
    x=538+151*i
    for j,kind in enumerate(('cosine','second','third')):
        row=next(r for r in data if r['loops']==m and r[kind]==.01)
        y=91+(-log10(row['swap'])-3)*37
        a=x+(j-1)*39
        color=orange if (j+1)%(i+1)==0 else teal
        svg.append(f'<rect x="{a-15}" y="{y:.2f}" width="30" height="{313-y:.2f}" fill="{color}"/>')
        label(a,332,str(j+1),14,muted,'middle')
    label(x,356,f'{m} loops',16,ink,'middle',700)
label(689,382,'Cycles per exchange. Teal marks cancellation guaranteed to first order.',14,muted,'middle')
svg.append('</svg>')
(ROOT/'tracking.svg').write_text('\n'.join(svg)+'\n')
