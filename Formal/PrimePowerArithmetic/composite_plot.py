"""SVG of the static gain sweep and an input missed by three-message sampling."""
from pathlib import Path
import json

root = Path(__file__).resolve().parent
data = json.loads((root/'composite_results.json').read_text())
ink,muted,rule = '#142d41','#456078','#d1dce5'
teal,rust,blue = '#00796e','#ac431b','#4357a4'
svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="424" viewBox="0 0 1000 424">',
       '<title>Gain sweep and the omitted message 90</title>',
       '<rect width="1000" height="424" fill="white"/>']


def label(x,y,value,color=ink,size=14,weight=400,anchor='start'):
    svg.append(f'<text x="{x}" y="{y}" font-family="Arial,sans-serif" font-weight="{weight}" '
               f'font-size="{size}" fill="{color}" text-anchor="{anchor}">{value}</text>')


def line(x,y,u,v,color=rule):
    svg.append(f'<path d="M{x} {y}L{u} {v}" stroke="{color}"/>')


def dots(points,color):
    path = ' '.join(f'{x:.2f},{y:.2f}' for x,y in points)
    svg.append(f'<polyline points="{path}" stroke="{color}" stroke-width="2.7" fill="none"/>')
    for x,y in points:
        svg.append(f'<circle cx="{x}" cy="{y}" r="3.7" fill="{color}"/>')


line(503,22,503,400)
label(24,36,'Three sampled messages',ink,21,700)
label(24,62,'Share of 18,021 inputs repaired incorrectly',muted,15)
label(78,99,'Direct',rust,15,700)
label(174,99,'BB1 XY',blue,15,700)
label(290,99,'BB1 XZ',teal,15,700)
for i in range(5):
    y = 358-58*i
    line(78,y,478,y)
    label(66,y+5,str(25*i)+'%',muted,14,400,'end')
for i in range(0,11,2):
    label(78+i*40,381,str(i)+'%',muted,14,400,'middle')
for mode,color in [('direct',rust),('xy',blue),('xz',teal)]:
    rows = [r for r in data['uniform'] if r['mode']==mode and (r['bias']==0 or r['bias']>=.001)]
    dots([(78+r['bias']*4000,358-r['forward']['wrong']*232/18021) for r in rows],color)
label(278,410,'Static gain error',muted,15,400,'middle')
label(529,36,'What the sample missed',ink,21,700)
label(529,62,'Message 90, ring 3. The correct error record is 1.',muted,15)
label(578,99,'Record from BB1 XZ',teal,15,700)
for i in range(3):
    y = 358-i*116
    line(578,y,968,y)
    label(565,y+5,f'{i/2:g}',muted,14,400,'end')
def x(v):
    return 578+(v-.0448)*390/.0052
for r in data['witness']:
    if r['bias']!=.045:
        label(x(r['bias']),381,f"{r['bias']*100:g}%",muted,14,400,'middle')
dots([(x(r['bias']),358-232*r['recorded_shifts'][0]) for r in data['witness']],teal)
label(781,316,'At 4.7% the ring',rust,15,700)
label(781,336,'misses the fault.',rust,15,700)
label(774,410,'Static gain error',muted,15,400,'middle')
svg.append('</svg>')
(root/'composite.svg').write_text('\n'.join(svg)+'\n')
