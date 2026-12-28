# -*- coding: utf-8 -*-
"""Figure 3, figures/shift.tex: arc length against eta for the geodesic of figure 1a."""
from pathlib import Path
from draw import *
OUT = Path(__file__).resolve().parents[1]/'figures'; OUT.mkdir(exist_ok=True)

c = 88/29; h = .005
def integral(lo, hi, k, n=400):                            # lambda^k dlambda/sqrt(R(lambda)) between neighbouring roots
    s = 0.
    for i in range(n):
        z = lo + (hi - lo)*sin(pi/2*(i + .5)/n)**2; p = 1.
        for r in (0., 1., c, 4., 9.):
            if r not in (lo, hi): p *= abs(z - r)
        s += 2*z**k/sqrt(p)
    return s*pi/2/n
I1, I2 = [integral(1., c, k) for k in range(3)], [integral(4., 9., k) for k in range(3)]
r = I2[1]/I1[1]; a = (I2[2] - r*I1[2])/(r*I1[0] - I2[0])
y = (1/3, 4/3, 2., -2/sqrt(29), 4/sqrt(29), -3/sqrt(29)); s = eta = 0.; arc = [(0., 0.)]
while eta < 5:
    m, e = step(y, h/2), step(y, h); eta += h/6*(1/P(y) + 4/P(m) + 1/P(e)); s += h; y = e; arc.append((s, eta))
e30 = arc[round(30/h)][1]; u = a*e30 - 30; print('a = %.6f, eta = %.6f, u = %.6f at s = 30' % (a, e30, u))
left = simplify([(e, s - a*e) for s, e in arc if e <= 4.01], .0015)
right = simplify([(a*e - 30, s - 30) for s, e in arc if abs(a*e - 30) <= 2.55], .0015)
def points(p, digits=3):
    t = ['(%.*f,%.*f)' % (digits, x, digits, z) for x, z in p]; return '\n'.join(''.join(t[i:i + 9]) for i in range(0, len(t), 9))
(OUT/'shift.tex').write_text(r'''\begin{figure}[htbp]
\centering
\begin{tikzpicture}
\begin{axis}[height=50mm,xmin=0,xmax=4,ymin=-1.1,ymax=1.35,ytick={-1,-.5,0,.5,1},
  xlabel={$\eta$},ylabel={$\ell(\eta)-a\eta$}]
\draw (axis cs:0,0)--(axis cs:4,0);
\addplot[no marks] coordinates {
%s};
\draw[densely dashed] (axis cs:%.5f,-1.1)--(axis cs:%.5f,%.5f);
\addplot[only marks,mark=*] coordinates {(%.5f,%.5f)};
\end{axis}
\begin{axis}[at={(80mm,0)},height=50mm,xmin=-2.5,xmax=2.5,ymin=-2.2,ymax=3.4,xtick={-2,...,2},ytick={-2,...,3},
  xlabel={$\gamma$},ylabel={$G_{30}(\gamma)$}]
\draw (axis cs:-2.5,0)--(axis cs:2.5,0);
\addplot[no marks] coordinates {
%s};
\draw[densely dashed] (axis cs:%.5f,-2.2)--(axis cs:%.5f,0);
\addplot[only marks,mark=*] coordinates {(%.5f,0)};
\end{axis}
\end{tikzpicture}
\caption{Определение $\eta$ по длине дуги $s=30$ для геодезической, показанной на рис.~\ref{fig:geometry}а. Здесь $a\approx11{,}86553$. На левом графике отмечено значение $\ell(\eta)-a\eta\approx-0{,}72073$ при искомом $\eta\approx2{,}58907$. Правый график показывает левую часть уравнения~\eqref{root}, точкой отмечен корень $\gamma\approx0{,}72073$. Для построения графиков мы проинтегрировали~\eqref{ode} совместно с $\dif\eta/\dif s=1/P$.}
\label{fig:shift}
\end{figure}
''' % (points(left), e30, e30, -u, e30, -u, points(right), u, u, u), encoding='utf-8', newline='\n')
