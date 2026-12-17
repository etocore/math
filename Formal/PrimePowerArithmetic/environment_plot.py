"""Render the computed trajectory as a compact GitHub-readable SVG."""
from pathlib import Path
from environment_flow import cartesian, W, G, rotate, np

seed = np.array([.73,0.,.35,-.15,.7,.44,0.,0.])
y,t = cartesian(seed,[(W,W,G)])
q,p = rotate(.7,.44,W*t)
gap = np.hypot(y[:,4]-q,y[:,5]-p)
ink,muted,blue,orange,green = '#122a3d','#445c6b','#2259be','#ba4a18','#007367'
svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="608" viewBox="0 0 1000 608">',
       '<title>Two exchanges with a freely advancing oscillator</title>',
       '<desc>Carrier positions swap and return. The environmental deviation from free motion returns to zero at each gate boundary.</desc>',
       '<rect width="100%" height="100%" fill="#fbfcfd"/>',
       '<g font-family="Arial, Helvetica, sans-serif">']


def label(x,y,s,size=16,color=ink,weight=400,anchor="start"):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{s}</text>')


def line(x,y,a,b,color='#ccd6dc',width=1):
    svg.append(f'<path d="M{x} {y} L{a} {b}" stroke="{color}" stroke-width="{width}"/>')


def curve(points,origin,scale,color):
    pts = ' '.join(f'{100+420*u:.1f},{origin-scale*v:.2f}' for u,v in zip(t[::2],points[::2]))
    svg.append(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="3" stroke-linejoin="round"/>')
    for j in [0,200,400]:
        svg.append(f'<circle cx="{100+420*t[j]}" cy="{origin-scale*points[j]}" r="5" fill="{color}"/>')


label(44,45,'Two exchanges while the environment moves forward',28,ink,700)
label(44,75,'Numerical integration of one carrier pair and one coupled oscillator',17,muted)
label(44,119,'Carrier displacement',19,ink,700)
for x,s,color in [(642,'Left',blue),(786,'Right',orange)]:
    line(x,114,x+26,114,color,3)
    label(x+34,120,s,16,color,600)
for x in (100,520,940):
    line(x,139,x,345)
    line(x,405,x,517)
for v in (-.8,0,.8):
    off = 242-118*v
    line(100,off,940,off)
    label(84,off+5,str(v),15,muted,400,'end')
curve(y[:,0],242,118,blue)
curve(y[:,1],242,118,orange)
label(44,386,'Environmental deviation from free motion',19,ink,700)
label(939,386,'Distance in position and momentum',15,muted,400,'end')
for v in (0,.025,.05):
    off=517-2060*v
    line(100,off,940,off)
    label(84,off+5,str(v),15,muted,400,'end')
curve(gap,517,2060,green)
for x,s,anchor in [(100,'0    Start','start'),(520,'1    Swapped','middle'),(940,'2    Restored','end')]:
    label(x,549,s,17,ink,600,anchor)
label(520,586,'The environment advances 0.756 cycles per exchange. Its initial state is never reinstated here.',16,muted,400,'middle')
svg.append('</g></svg>')
Path(__file__).with_name('environment.svg').write_text('\n'.join(svg)+'\n',encoding='utf-8')
