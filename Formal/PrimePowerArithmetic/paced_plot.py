"""Plot accumulated phase versus clock position and recorded gain errors."""
from math import pi
from pathlib import Path
import json
import numpy as np
from paced_flow import ETA, GAIN, K, SEED, wave

root = Path(__file__).parent
data = json.loads((root/'clock_gain.json').read_text())
ink,sub,rule = '#192e43','#456078','#dbe3eb'
teal,rust = '#007873','#ae4216'
svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="414" viewBox="0 0 1000 414">',
       '<title>Accumulated swap angle versus clock position and fraction of words missed with gain error</title>',
       '<rect width="1000" height="414" fill="white"/>']


def label(x,y,s,color=ink,size=15,weight=400,anchor='start'):
    svg.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-family="Arial, sans-serif" '
               f'font-weight="{weight}" text-anchor="{anchor}">{s}</text>')


def line(x,y,u,v,c=rule):
    svg.append(f'<path d="M{x} {y}L{u} {v}" stroke="{c}"/>')


def curve(x,y,color,markers=False):
    points = ' '.join(f'{a:.1f},{b:.1f}' for a,b in zip(x,y))
    svg.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="3"/>')
    if markers:
        for a,b in zip(x,y):
            svg.append(f'<circle cx="{a}" cy="{b}" r="4.5" fill="{color}"/>')


label(28,34,'How the clock produces the swap',ink,21,700)
label(28,61,'Extra angle of the difference mode, in half turns',sub)
label(530,34,'How often a repair fails',ink,21,700)
label(530,61,'Share of 18,021 inputs with at least one wrong ring',sub)
line(504,23,504,392)
s = np.linspace(0,1,4097)
X,Y,U,V = SEED[4:8]
alpha = K*(X*X+Y*Y-U*U-V*V)/2
f = np.array([wave(t,alpha)[0] for t in s])
left = lambda x:82+378*x
right = lambda x:592+354*x/500
y = lambda a:301-122*a
for value in (-.5,0,.5,1.,1.5):
    line(82,y(value),460,y(value),rule if value else sub)
    label(69,y(value)+5,f'{value:g}',sub,14,400,'end')
for x in (0,.25,.5,.75,1):
    label(left(x),383,f'{x:g}',sub,14,400,'middle')
for eta,color in ((ETA,teal),(0,rust)):
    rate = GAIN*f*(1+eta*f)/pi
    total = np.r_[0,np.cumsum((rate[1:]+rate[:-1])/8192)]
    assert abs(total[-1]-(1 if eta else 0))<1e-11
    curve(left(s[::16]),y(total[::16]),color)
label(82,93,'Paced clock',teal,15,700)
label(231,93,'Uniform clock',rust,15,700)
label(270,406,'Clock position',sub,15,400,'middle')
for value in (0,.25,.5,.75,1):
    line(592,364-236*value,946,364-236*value)
    label(580,369-236*value,f'{100*value:g}%',sub,14,400,'end')
for x in range(0,501,100):
    label(right(x),383,str(x),sub,14,400,'middle')
for mode,color in (('paced',teal),('direct',rust)):
    rows = [r for r in data['rows'] if r['mode']==mode and r['ppm']<=500]
    xs = np.array([r['ppm'] for r in rows])
    ys = np.array([r['wrong']/data['cases'] for r in rows])
    curve(right(xs),364-236*ys,color,True)
label(592,93,'Paced clock',teal,15,700)
label(731,93,'Direct swap',rust,15,700)
label(769,406,'Gain error in parts per million',sub,15,400,'middle')
svg.append('</svg>')
(root/'paced.svg').write_text('\n'.join(svg)+'\n')
