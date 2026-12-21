"""Regenerate the plots in the Russian manuscript."""

import argparse
import math
from math import log10
from pathlib import Path
from statistics import median

from check import read, select as lines, stress


def plots(out):
    detail = read("open_errors.csv")
    closed = read("closed/errors.csv")
    dp = read("closed/dp.csv")
    stress_rows = list(stress())
    ns = [1, 2, 5, 10, 20, 50, 100]
    p = []

    def cols(rows, key):
        return [float(r[key]) for r in rows]

    def xy(x,y): return f'({x:.2f},{y:.2f})'
    def t(x,y,txt,align='',col='ax',size=''):
        p.append(r'\put'+xy(x,y)+r'{\makebox(0,0)'+('['+align+']' if align else '')+r'{\color{jp'+col+'}'+size+' '+txt+'}}%')
    def line(a,c='grid',w=.36,fill=False):
        p.append(r'{\color{jp'+c+r'}\linethickness{'+str(w)+r'pt}'+(r'\polygon*' if fill else r'\polyline')+''.join(xy(*tt) for tt in a)+'}%')
    def dotted(a,b,c='grid',w=.34):
        x,y=a; X,Y=b; N=int(math.hypot(X-x,Y-y)/5)
        dx,dy=(X-x)/N,(Y-y)/N
        for i in range(N): line([(x+i*dx,y+i*dy),(x+(i+.52)*dx,y+(i+.52)*dy)],c,w)
    def mark(x,y,s,c,r=2.35):
        if s in ['o','O']:
            if s=='O': mark(x,y,'o','white',r)
            p.append(r'{\color{jp'+c+r'}\linethickness{.92pt}\put'+xy(x,y)+r'{\circle'+('*' if s=='o' else '')+'{'+str(r*2)+'}}}%')
        elif s=='s':
            a=r*.85
            line([(x-a,y-a),(x-a,y+a),(x+a,y+a),(x+a,y-a)],c,1,True)
        elif s=='d':
            a=r*1.17
            line([(x-a,y),(x,y+a),(x+a,y),(x,y-a)],c,1,True)
        elif s=='t': line([(x-r*1.15,y-.85*r),(x,y+r*1.23),(x+r*1.15,y-.85*r)],c,1,True)
    def leg(x,y,s,c,title,bar=False):
        if bar: line([(x-8,y),(x+8,y)],c,1.05)
        mark(x,y,s,c,2.4)
        t(x+10 if bar else x+6,y,title,'l')
    def power(k):
        return '$10^{'+str(k)+'}$'
    def begin(h):
        nonlocal p
        p=[r'\begingroup\setlength{\unitlength}{1pt}\fontsize{9}{11}\selectfont%',
           r'\definecolor{jpax}{HTML}{1E3141}%',
           r'\definecolor{jpline}{HTML}{80909B}%',
           r'\definecolor{jpgrid}{HTML}{CCD6DC}%',
           r'\definecolor{jpnavy}{HTML}{154D78}%',
           r'\definecolor{jptile}{HTML}{B54524}%',
           r'\definecolor{jpteal}{HTML}{007864}%',
           r'\definecolor{jpgray}{HTML}{605D68}%',
           r'\definecolor{jpwhite}{HTML}{FFFFFF}%',
           r'\begin{picture}(430,'+str(h)+')%']
    def end(filename):
        p.extend([r'\end{picture}%',r'\endgroup%'])
        (out/(filename+'.tex')).write_text('\n'.join(p)+'\n',encoding='utf-8')
    def axes(x0,x1,y0,y1,xtick,ytick,vert=True):
        for x,label in xtick:
            if vert: line([(x,y0),(x,y1)],'grid',.31)
            line([(x,y0),(x,y0-2.5)],'line',.6)
            t(x,y0-10,label)
        for y,label in ytick:
            line([(x0,y),(x1,y)],'grid',.36)
            t(x0-5.5,y,label,'r')
        line([(x0,y1),(x0,y0),(x1,y0)],'line',.6)
    def series(xx,yy,s,c,r):
        line(list(zip(xx,yy)),c,1.05)
        for x,y in zip(xx,yy): mark(x,y,s,c,r)
    # Figure 3. Returns
    begin(184)
    X=lambda n:40+(221-40)*log10(n)/2
    Y=lambda v:30+(164-30)*(log10(v)+15.33)/9.63
    axes(35,226,30,164,[(X(n),'$'+str(n)+'$') for n in ns],[(Y(10**i),power(i))for i in range(-15,-5,2)])
    t(130,5,'Число оборотов $n$')
    t(130,175,r'\textit{а)}\enspace Медиана $E_x$ по восьми траекториям')
    for m,s,c in [('DP14','d','teal'),('DPproj14','t','gray'),('K','O','navy'),('T','o','tile')]:
        yy=[]
        for n in ns:
            z=lines(dp,solver=m,n=n,half='0.0') if m.startswith('D') else lines(closed,method=m,n=n,half='0.0',grid='near',bits=53)
            assert len(z)==8
            yy.append(Y(median(cols(z,'Ex'))))
        series([X(n) for n in ns],yy,s,c,2.65 if m=='K' else 1.85 if m=='T' else 2.3)
    leg(62,151,'d','teal','Дорман--Принс',True)
    leg(62,138,'t','gray','С коррекцией',True)
    leg(62,125,'O','navy','Карни',True)
    leg(62,112,'o','tile',r'$\mathrm{T}$',True)
    X=lambda v:279+134*(log10(v)+16.22)/4.32
    Y=lambda v:30+134*(log10(v)+16.22)/4.32
    axes(279,413,30,164,[(X(10**i),power(i))for i in range(-16,-11)],[(Y(10**i),power(i)) for i in range(-16,-11)])
    dotted((279,30),(413,164),'line',.82)
    k=lines(closed,method='K',grid='near',bits=53,half='0.0')
    a=lines(closed,method='T',grid='near',bits=53,half='0.0')
    assert len(k)==len(a)==56
    for u,v in zip(k,a):
        assert (u['case'], u['n'])==(v['case'], v['n'])
        x,y=float(u['Ex']),float(v['Ex'])
        mark(X(x),Y(y),'o' if y<x else 's','tile' if y<x else 'navy',1.72)
    t(346,5,'$E_x$ по методу Карни')
    t(346,175,r'\textit{б)}\enspace $E_x$ по методу $\mathrm{T}$')
    t(285,152,'Точнее Карни','l','navy',r'\footnotesize')
    t(407,40,'Точнее $\\mathrm T$','r','tile',r'\footnotesize')
    end('fig_returns')

    # Figure 4. Open geodesics, 200 queries in each group, 8 groups
    begin(166)
    X=lambda d:39+378*(d+2)/4
    Y=lambda v:30+115*(log10(v)+16.84)/3.18
    axes(39,417,30,145,[(X(n/2),'$1$' if n==0 else power(n//2))for n in range(-4,5,2)],[(Y(10**i),power(i))for i in range(-16,-13)],False)
    for i in range(1,8):
        line([(X(-2+i/2),30),(X(-2+i/2),145)],'grid',.35)
    t(228,5,r'Длина дуги $s/\sqrt{D_3}$')
    t(39,158,r'Ошибка положения $E_x$','l')
    leg(190,158,'s','navy','Карни')
    leg(254,158,'o','tile',r'$\mathrm{T}$')
    leg(300,158,'d','teal',r'$\mathrm{H}$')
    for i in range(8):
        data=lines(detail,sample='old',bits=53,index=i)
        assert len(data)==200
        for j,(m,s,c) in enumerate([('K','s','navy'),('T','o','tile'),('H','d','teal')]):
            a=sorted(cols(data,m+'_Ex'))
            q1,r,q3=[Y(median(k)) for k in (a[:100],a,a[100:])]
            assert 30<=q1<r<q3<=145, [i,m,q1,r,q3]
            x=X(-1.75+i*.5)+10*(j-1)
            line([(x,q1),(x,q3)],c,1.1)
            for q in (q1,q3): line([(x-2.6,q),(x+2.6,q)],c,.88)
            mark(x,r,s,c,2.5)
    end('fig_open')
    # Figure 5. Near D2
    begin(163)
    leg(80,156,'s','navy','Карни',True)
    leg(150,156,'o','tile',r'$\mathrm{T}$',True)
    leg(202,156,'d','teal',r'$\mathrm{T}$ с расширенной областью суммирования',True)
    for bits,x0,ymin,ymax,yt in [(53,34,-16.55,-6,range(-16,-5,2)),(143,256,-45,-9,range(-44,-9,8))]:
        x1=x0+166
        X=lambda d:x0+7+(d-2)*(x1-x0-14)/12
        Y=lambda v:30+98*(log10(v)-ymin)/(ymax-ymin)
        axes(x0,x1,30,128,[(X(n),str(n)) for n in range(2,15,2)],[(Y(10**i),power(i))for i in yt])
        t((x0+x1)/2,5,r'$-\log_{10}\delta_c$')
        t((x0+x1)/2,138,r'Медиана $E_x$ при '+str(bits)+' битах')
        z = [(power, values) for b, power, _, _, values in stress_rows if b == bits]
        for i,(s,c) in enumerate([('s','navy'),('o','tile'),('d','teal')]):
            xx=[X(power) for power,_ in z]
            yy=[Y(values[i]) for _,values in z]
            assert all(30<=y<=128 for y in yy)
            series(xx,yy,s,c,2.4 if i<2 else 1.9)
    end('fig_boundary')


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="empty output directory")
    parser.add_argument("--all", action="store_true", help="include figures 1 and 2 (NumPy and ReportLab)")
    args = parser.parse_args()
    if args.all:
        from illustrations import geometry, shift
    args.folder.mkdir(parents=True, exist_ok=True)
    if any(args.folder.iterdir()):
        parser.error("choose an empty directory")
    plots(args.folder)
    if args.all:
        geometry(args.folder)
        shift(args.folder)
