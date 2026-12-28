# -*- coding: utf-8 -*-
"""Figure 1, figures/geometry.pdf."""
from pathlib import Path
from draw import *
OUT = Path(__file__).resolve().parents[1]/'figures'; OUT.mkdir(exist_ok=True)

x0 = (1/3, 4/3, 2.); O = (sqrt(3/8), 0., 3*sqrt(5/8))
view = View(); W, H = 442., 206.; S = min((W/3 - 12)/2/view.w, (H - 3)/2/view.h); page = Page(W, H)
for i in range(3):
    place = lambda q: [(W*(i + .5)/3 + S*a, H/2 + S*b) for a, b in q]
    draw = lambda points, width: [page.line(place(q), width) for q in view.visible(points)]
    for k in range(3): draw(section(k), .7)
    if i < 2:                                              # one arc of length 700 for each family
        c, v = [(88/29, (-2/sqrt(29), 4/sqrt(29), -3/sqrt(29))), (902/171, (3/sqrt(19), -1/sqrt(19), -3/sqrt(19)))][i]
        g = geodesic(x0, v, 700.); drift = max(abs(caustic(y) - c) for y in g[::50]); print('c = %.6f, change of c along the arc %.1e' % (c, drift)); assert drift < 1e-6
        draw(g, .25)
    else:                                                  # 24 geodesics from an umbilic point to the opposite one
        n = (O[0], 0., O[2]/9); r = sqrt(dot(n, n)); e = (n[2]/r, 0., -n[0]/r)
        for j in range(24):
            f = 2*pi*(j + .5)/24; g = geodesic(O, (cos(f)*e[0], sin(f), cos(f)*e[2]), 8.)
            far = [sum((a + b)**2 for a, b in zip(y, O)) for y in g]; m = min(range(len(far)), key=far.__getitem__); assert far[m] < 1e-4
            draw(g[:m + 1], .25)
        for z in (O[2], -O[2]): page.dot(*place([view.xy((O[0], 0., z))])[0], 1.5)       # the two visible umbilic points
    page.line(place(view.outline()), .45)
page.save(OUT/'geometry.pdf')
