# -*- coding: utf-8 -*-
"""Figures 4 (right part), 5 and 6 from the files in data: figures/fig_inverse.tex, fig_open.tex, fig_boundary.tex.  Standard library only."""
import csv, json
from math import pi
from pathlib import Path
from statistics import median
from draw import simplify
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT/'figures'; OUT.mkdir(exist_ok=True)
read = lambda name: list(csv.DictReader(open(ROOT/'data'/name, encoding='utf-8-sig', newline='')))
write = lambda name, text: (OUT/name).write_text(text, encoding='utf-8', newline='\n')

# figure 4
C = json.load(open(ROOT/'data'/'inverse_curve.json')); chi0 = C['y1']['chi0']; assert abs(chi0 - C['y2']['chi0']) < 1e-9
def curve(k):
    p = ['(%.3f,%.3f)' % q for q in simplify([tuple(q) for q in C[k]['curve'] if abs(q[1]) < 1.7], .002)]; return '\n'.join(''.join(p[i:i + 9]) for i in range(0, len(p), 9))
write('fig_inverse.tex', r'''\begin{tikzpicture}
\node[inner sep=0,anchor=south west] (E) at (0,0) {\includegraphics[width=43mm]{cutlocus.pdf}};
\begin{scope}[x={(E.south east)},y={(E.north west)},every node/.style={fill=white,inner sep=.8pt,font=\small}]
\node at (.225,.785) {$y^{(1)}$};
\node at (.80,.315) {$y^{(2)}$};
\end{scope}
\begin{axis}[at={(60mm,3.5mm)},width=96mm,height=65mm,xmin=-.75,xmax=2.7,ymin=-1.3,ymax=1.5,ytick={-1,-.5,0,.5,1},
  xtick={%.5f,0,%.5f,%.5f},xticklabels={$-\chi_0$,$0$,$\pi/2$,$\pi-\chi_0$},xlabel={$\chi$},ylabel={$S'$}]
\draw (axis cs:-.75,0)--(axis cs:2.7,0);
\draw[dotted,line width=.5pt] (axis cs:0,-1.3)--(axis cs:0,1.5) (axis cs:%.5f,-1.3)--(axis cs:%.5f,1.5);
\addplot[no marks] coordinates {
%s};
\addplot[no marks,dashed] coordinates {
%s};
\addplot[only marks,mark=*] coordinates {(%.5f,0)(%.5f,0)};
\node[font=\small] at (axis cs:-.33,1.33) {левая};
\node[font=\small] at (axis cs:.785,1.33) {средняя ветвь};
\node[font=\small] at (axis cs:2.12,1.33) {правая};
\node[font=\small] at (axis cs:1.02,-.45) {$y^{(1)}$};
\node[font=\small] at (axis cs:1.30,.36) {$y^{(2)}$};
\end{axis}
\end{tikzpicture}%%
''' % (-chi0, pi/2, pi - chi0, pi/2, pi/2, curve('y1'), curve('y2'), C['y1']['root'], C['y2']['root']))

# figure 5: medians and quartiles, 200 arcs in each of the eight intervals of length
rows = [r for r in read('direct.csv') if r['set'] == 'main']; table = {'Karney_Ex': [], 'Ex': []}
for i in range(8):
    z = [r for r in rows if r['index'] == str(i)]; assert len(z) == 200
    for m, shift in (('Karney_Ex', -.045), ('Ex', .045)):
        v = sorted(float(r[m]) for r in z); q = median(v); table[m].append('%.4g %.3g %.3g %.3g' % (10**(-1.75 + .5*i + shift), q, q - median(v[:100]), median(v[100:]) - q))
write('fig_open.tex', r'''\begin{tikzpicture}
\begin{axis}[width=112mm,height=64mm,xmode=log,ymode=log,xmin=1e-2,xmax=1e2,ymin=4e-17,ymax=2.5e-14,
  xlabel={$s/\sqrt{D_3}$},ylabel={$E_x$},legend pos=north west]
\addplot[mark=o,error bars/.cd,y dir=both,y explicit] table[y error minus=down,y error plus=up] {
s median down up
%s
};
\addplot[mark=*,error bars/.cd,y dir=both,y explicit] table[y error minus=down,y error plus=up] {
s median down up
%s
};
\legend{метод Карни,тета-функции}
\end{axis}
\end{tikzpicture}%%
''' % ('\n'.join(table['Karney_Ex']), '\n'.join(table['Ex'])))

# figure 6: neighbourhood of c = D2, medians over 600 arcs
rows = read('near.csv'); E, N = {}, {}
for s in ('direct', 'dual'):
    E[s], N[s] = [], []
    for p in range(2, 15, 2):
        z = [r for r in rows if r['power'] == str(p) and r['series'] == s]; assert len(z) == 600
        E[s].append('(1e-%d,%.3g)' % (p, median(float(r['Ex']) for r in z if r['ok'] == '1')))
        N[s].append('(1e-%d,%g)' % (p, median(int(r['terms']) for r in z)*(2 if s == 'direct' else 1)))      # n and -n are stored together
write('fig_boundary.tex', r'''\begin{tikzpicture}
\begin{axis}[xmode=log,ymode=log,x dir=reverse,xmin=1e-15,xmax=1e-1,ymin=1e-16,ymax=4e-13,xtick={1e-2,1e-5,1e-8,1e-11,1e-14},
  xlabel={$\delta_c$},ylabel={$E_x$},legend pos=north west]
\addplot[mark=o] coordinates {%s};
\addplot[mark=*] coordinates {%s};
\legend{исходный ряд,двойственный ряд}
\end{axis}
\begin{axis}[at={(80mm,0)},xmode=log,x dir=reverse,xmin=1e-15,xmax=1e-1,ymin=0,ymax=250,xtick={1e-2,1e-5,1e-8,1e-11,1e-14},
  xlabel={$\delta_c$},ylabel={число слагаемых $\Theta_1$}]
\addplot[mark=o] coordinates {%s};
\addplot[mark=*] coordinates {%s};
\end{axis}
\end{tikzpicture}%%
''' % (''.join(E['direct']), ''.join(E['dual']), ''.join(N['direct']), ''.join(N['dual'])))
print('fig_inverse.tex, fig_open.tex, fig_boundary.tex')
