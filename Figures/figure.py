"""Replot Fig. 1 with the unchanged 25 exact rows of Figure_1.csv.

Run python3 -B figure.py --check with Python 3.11 or later.
Run python3 -B figure.py to draw the two panels using Inkscape 1.4
and Liberation Sans. Existing copies of Fig1.svg/.pdf/.eps/.png in this
directory are replaced. No network access or external data are required.
"""
import csv
from fractions import Fraction as F
import hashlib
from pathlib import Path
import subprocess
import sys
from xml.sax.saxutils import escape

work = Path(__file__).resolve().parent
src = work / 'Figure_1.csv'
if not __debug__:
    raise SystemExit('Please run Python with assertions enabled.')
assert hashlib.sha256(src.read_bytes()).hexdigest() == (
    'd5ad07584919728fbd73515f24d4643434f800ef05ba1f0108ec1765b92c567c'
)
with src.open(encoding='ascii', newline='') as stream:
    rows = csv.reader(stream)
    assert next(rows) == 'q12 q1j q2j loss_each_of_six loss_seventh worst_loss'.split()
    data = [list(map(F, r)) for r in rows]
assert len(data) == 25
for i, (m, p, q, loss, h, maximum) in enumerate(data):
    assert (m, p, q) == (F(i, 48), F(1, 6)-m/3, F(1, 6))
    assert m+3*p+3*q == 1 and min(m, p, q) >= 0
    assert loss == F(5, 12) and h == (F(5, 6)+m/3)*F(4, 9)
    assert maximum == max(loss, h)
assert data[15][-2:] == [F(5, 12)]*2 and data[16][-1] == F(34, 81)
assert data[16][-1] - data[15][-1] == F(1, 324)

# Drawing coordinates are in typographical points. Each segment joins
# exact endpoints of an affine function, as in the original plot.
W, H = 119*72/25.4, 344
ink, mid, light = '#121212', '#494949', '#bbbbbb'
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="119mm" '
       f'height="{H*25.4/72:.6f}mm" viewBox="0 0 {W} {H}">',
       '<title>Probability allocation and worst normalised loss at transfer factor three</title>',
       '<desc>Probability on pair 12 ranges from zero to one half. The maximum '
       'normalised loss is 5/12 up to probability 5/16. It then increases to 4/9.</desc>',
       f'<rect width="{W}" height="{H}" fill="white"/>']

def line(x, y, x2, y2, c=ink, w=.65, pattern=None):
    dash = '' if not pattern else f' stroke-dasharray="{pattern}"'
    svg.append(f'<line x1="{x}" y1="{y}" x2="{x2}" y2="{y2}" '
               f'stroke="{c}" stroke-width="{w}"{dash}/>')

def dot(x, y, r=2.3):
    svg.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{ink}"/>')

def label(x, y, text, size=9, bold=False, side='middle', rotate=False, c=ink):
    weight = 'bold' if bold else 'normal'
    turn = f' transform="rotate(-90 {x} {y})"' if rotate else ''
    svg.append(f'<text x="{x}" y="{y}" text-anchor="{side}" '
               f'font-family="Liberation Sans" font-size="{size}" '
               f'fill="{c}" font-weight="{weight}"{turn}>{escape(text)}</text>')

left, right = 46, 323
def xx(m):
    return left+float(m)*2*(right-left)
for panel in (0, 1):
    top, bottom = 12+panel*162, 139+panel*162
    low, high = (F(9, 25), F(4, 9)) if panel else (F(0), F(1, 2))
    def yy(v):
        return bottom-float((v-low)/(high-low))*(bottom-top)
    svg.append(f'<g id="panel-{"ab"[panel]}">')
    label(5, top+1, 'ab'[panel], 11, True, 'start')
    label(12, (top+bottom)/2+5, ('Probability per pair', 'Normalised expected loss')[panel],
          size=9.4, rotate=True)
    for v in ([F(3, 8), F(5, 12), F(4, 9)] if panel else [F(0), F(1, 6), F(1, 3), F(1, 2)]):
        line(left, yy(v), right, yy(v), light, .40)
        label(left-5, yy(v)+3, str(v), side='end')
    line(left, top, left, bottom)
    line(left, bottom, right, bottom)
    for v in (F(0), F(1, 8), F(5, 16), F(1, 2)):
        x = xx(v)
        line(x, bottom, x, bottom+3)
        label(x, bottom+13, str(v), bold=(v == F(5, 16)))
    cut = xx(F(5, 16))
    line(cut, top, cut, bottom, mid, .7, '1.4 2.2')

    def trace(i, start, end, colour, stroke, pattern=None):
        a, b = data[start], data[end]
        assert all((r[i]-a[i])*(b[0]-a[0]) == (r[0]-a[0])*(b[i]-a[i])
                   for r in data[start:end+1])
        line(xx(a[0]), yy(a[i]), xx(b[0]), yy(b[i]), colour, stroke, pattern)

    if panel == 0:
        trace(0, 0, 24, ink, 1.8)
        trace(1, 0, 24, mid, 1.45, '5 2.8')
        trace(2, 0, 24, mid, 1.1)
        label(269, 27, '12', 10, True)
        label(297, 90, '2j', 10, True)
        label(160, 128, '1j', 10, True)
        for v in data[15][:3]:
            dot(cut, yy(v))
    else:
        trace(3, 15, 24, mid, 1.2, '5 2.8')
        trace(4, 0, 15, mid, 1.2, '5 2.8')
        trace(5, 0, 15, ink, 1.9)
        trace(5, 15, 24, ink, 1.9)
        dot(cut, yy(F(5, 12)))
        label(112, 208, 'First six models', 9, True)
        label(157, 265, 'Seventh model', 9, True)
        line(147, 256, xx(data[8][0]), yy(data[8][4]), mid, .65)
        label(259, 186, 'Worst loss', 9, True)
        label((left+cut)/2, 183.5, 'Optimum', 9, True)
        dot(xx(data[16][0]), yy(data[16][-1]))
        line(xx(data[16][0]), yy(data[16][-1]), 268, 247, ink, .65)
        label(269, 257, '34/81 at 1/3', 9, True)
        line(left, 190, cut, 190, ink, .8)
        line(left, 187, left, 193)
        line(cut, 187, cut, 193)
    svg.append('</g>')
label((left+right)/2, 334, 'Probability assigned to pair 12', 9.5)
drawing = '\n'.join(svg+['</svg>'])+'\n'

if sys.argv[1:] == ['--check']:
    assert drawing == (work/'Fig1.svg').read_text(encoding='utf-8')
    print('PASS  25 exact rows, two break-point checks and both vector panels')
elif sys.argv[1:]:
    raise SystemExit('Use --check or no argument.')
else:
    (work/'Fig1.svg').write_bytes(drawing.encode('utf-8'))
    for ext in ('pdf', 'eps', 'png'):
        subprocess.run(['inkscape', 'Fig1.svg', '--export-area-page',
                        '--export-filename=Fig1.'+ext, '--export-dpi=1200',
                        '--export-background=white'], check=True, cwd=work)
    print('PASS  vector and raster exports complete')
