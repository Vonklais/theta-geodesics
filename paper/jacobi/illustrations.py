"""Figures 1 and 2. Integrate the Cartesian equations independently of the theta solver."""

from math import sqrt, sin, cos, pi

import numpy as np
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.units import mm


# X'' = -k D^{-1}X, X measured by arc length. Extrapolate modified midpoint
# through even orders. Check against two half-steps and conservation laws.
def ode(y):
    a,b,c,u,v,w=y[:6]
    k=-(u*u+v*v/4+w*w/9)/(a*a+b*b/16+c*c/81)
    dy = (u,v,w,k*a,k*b/4,k*c/9)
    if len(y) == 7:
        return dy + (1./(36*(a*a+b*b/16+c*c/81)),)
    return dy

def add(y,h,z):
    return tuple(a+h*b for a,b in zip(y,z))

def midpoint(y0,h,n,f):
    dt=h/n
    y,z=y0,add(y0,dt,f)
    for i in range(1,n): y,z=z,add(y,2*dt,ode(z))
    return tuple(0.5*(a+b) for a,b in zip(z,add(y,dt,ode(z))))

def advance(y,h):
    f=ode(y); row=[]
    for n in (2,4,6,8,10):
        new=[midpoint(y,h,n,f)]
        for j,old in enumerate(row):
            a=1/((n/(n-2*j-2))**2-1)
            new.append(tuple(x+a*(x-z) for x,z in zip(new[-1],old)))
        row=new
    return row[-1]

def solution(y,L,stepnum):
    traj=[y]
    for i in range(L*stepnum):
        traj.append(advance(traj[-1],1./stepnum))
    return np.array(traj)

def check(sol, c):
    x=sol[:,:3]
    v=sol[:,3:6]
    xx=np.sum(x*x/D,axis=1)
    vv=np.sum(v*v,axis=1)
    xv=np.sum(x*v/D,axis=1)
    cc=36*np.sum(x*x/(D*D),axis=1)*np.sum(v*v/D,axis=1)
    errors=[float(max(abs(a))) for a in (xx-1,vv-1,xv,cc-c)]
    print("c =",c,"quadric, unit speed, tangency, integral residuals",errors)
    return max(errors)

D=np.array([1.,4.,9.])
x0=(1/3,4/3,2.)


def geometry(folder):
    um=(sqrt(3/8),0.,3*sqrt(5/8))
    umbilics=np.array([(e*um[0],0.,f*um[2]) for e in (-1,1) for f in (-1,1)])
    cases=[
        (88/29,80,x0+(-2/sqrt(29),4/sqrt(29),-3/sqrt(29))),
        (902/171,80,x0+(3/sqrt(19),-1/sqrt(19),-3/sqrt(19))),
        (4,28,um+(sqrt(5)/8,sqrt(32)/8,-3*sqrt(3)/8)),
    ]
    def curvature(c):
        t=np.linspace(0,2*pi,501); s=np.sin(t); z=np.cos(t)
        for sign in (-1.,1.):
            if c<4:
                yield np.array([sign*np.sqrt((c-1)*(3+5*s*s)/24),2*sqrt((4-c)/3)*s,3*sqrt((9-c)/8)*z]).T
            elif c>4:
                yield np.array([sqrt((c-1)/8)*s,2*sqrt((c-4)/5)*z,sign*3*np.sqrt((9-c)*(8-3*s*s)/40)]).T

    W,H=154*mm,65*mm
    paper=canvas.Canvas(str(folder/'geometry.pdf'), pagesize=(W,H),pageCompression=1,invariant=1)
    paper.setTitle("Jacobi geodesics on a triaxial ellipsoid")
    paper.setAuthor("")
    paper.setLineCap(1); paper.setLineJoin(1)
    theta=0.44; phi=0.25
    n=np.array([cos(theta)*cos(phi),sin(theta)*cos(phi),sin(phi)])
    A=np.array([[-sin(theta),cos(theta),0.],[-cos(theta)*sin(phi),-sin(theta)*sin(phi),cos(phi)]])
    axes=np.sqrt(D)
    tr=A*axes[None,:]
    S=min((W/3-9)/2/np.linalg.norm(tr[0]),(H-5)/2/np.linalg.norm(tr[1]))
    outline=(S*np.linalg.cholesky(tr@tr.T))
    def shape():
        paper.saveState()
        aa,bb=outline
        paper.transform(aa[0],bb[0],aa[1],bb[1],0,0)
        p=paper.beginPath();p.circle(0,0,1.)
        paper.clipPath(p,stroke=0,fill=0)
        paper.radialGradient(-.36,.41,1.56,[HexColor(c) for c in ('#FEFFFF','#F7FBFC','#E9F1F4','#CDDBE2')],positions=[0,.45,.79,1.],extend=True)
        paper.restoreState()
        t=np.linspace(0,2*pi,401); silhouette=np.stack([np.cos(t),np.sin(t)],axis=1)@outline.T
        stroke(silhouette,'#536B7D',.68)

    def stroke(q,col,w):
        if len(q)<2:return
        p=paper.beginPath();p.moveTo(*q[0])
        for xy in q[1:]: p.lineTo(*xy)
        paper.setStrokeColor(HexColor(col));paper.setLineWidth(w);paper.drawPath(p,stroke=1,fill=0)

    def split(points,near):
        xy=S*points@A.T
        weight=(points@(n/D))*(1 if near else -1)
        cur=[]
        if weight[0]>=0:cur.append(xy[0])
        for i in range(1,len(xy)):
            a,b=weight[i-1:i+1]
            if (a>=0)!=(b>=0):
                cur.append(xy[i-1]+a/(a-b)*(xy[i]-xy[i-1]))
                if a>=0:
                    yield cur;cur=[]
            if b>=0:cur.append(xy[i])
        if len(cur)>1:yield cur

    def drawline(points,near,col,width,halo=0):
        for q in split(points,near):
            if halo:stroke(q,'#F9FCFC',width+halo)
            stroke(q,col,width)

    def grid():
        t=np.linspace(0,2*pi,401);c=np.cos(t);s=np.sin(t)
        for lat in (-pi/4,0.,pi/4):
            points=np.array([cos(lat)*c,2*cos(lat)*s,3*sin(lat)*np.ones_like(t)]).T
            drawline(points,True,'#B8C9D0',.38)
        for az in (0.,pi/4,pi/2,3*pi/4):
            points=np.array([cos(az)*c,2*sin(az)*c,3*s]).T
            drawline(points,True,'#B8C9D0',.38)

    def mark(p):
        u,v=S*A@p
        near=p@(n/D)>0
        paper.saveState()
        paper.translate(u,v);paper.rotate(45.)
        paper.setLineWidth(1.7)
        paper.setStrokeColor(HexColor('#FFFFFF'))
        paper.rect(-1.6,-1.6,3.2,3.2,stroke=1,fill=0)
        paper.setLineWidth(1.)
        paper.setStrokeColor(HexColor('#006D68'))
        paper.setFillColor(HexColor('#006D68' if near else '#FFFFFF'))
        paper.rect(-1.6,-1.6,3.2,3.2,stroke=1,fill=1)
        paper.restoreState()

    for i,(c,L,y) in enumerate(cases):
        sol=solution(y,L,32)
        ref=solution(y,L,64)[::2]
        diff=np.max(np.linalg.norm(sol-ref,axis=1))
        print('Max trajectory discrepancy',diff)
        err=check(ref,c)
        assert diff < 1e-8 and err < 1e-9
        paper.saveState()
        paper.translate(W*(i+.5)/3, H/2)
        shape()
        for near in (False,True):
            if near:grid()
            for line in curvature(c):
                assert np.max(abs(np.sum(line**2/D,axis=1)-1)) < 1e-13
                assert np.max(abs(np.sum(line**2/(D-c),axis=1)-1)) < 1e-13
                drawline(line,near,'#BF4F2C' if near else '#E9AC95',1.06 if near else .73)
            drawline(ref[:,:3],near,'#143F6A' if near else '#8AAACC',1.08 if near else .71,.33 if near else 0)
        for p in umbilics:mark(p)
        if i<2:
            paper.setFillColor(HexColor('#151D24'));paper.setStrokeColor(HexColor('#FFFFFF'));paper.setLineWidth(.9)
            paper.circle(*(S*A@np.array(y[:3])),2.20,stroke=1,fill=1)
        paper.restoreState()
    paper.showPage();paper.save()


def shift(folder):
    c=88./29
    y=x0+(-2/sqrt(29),4/sqrt(29),-3/sqrt(29),0.0)

    def moments(lo,hi,n):
        t,w=np.polynomial.legendre.leggauss(n)
        z=lo+(hi-lo)*np.sin(pi/4*(t+1))**2
        p=np.ones_like(z)
        for r in (0.,1.,c,4.,9.):
            if r not in (lo,hi): p*=abs(z-r)
        W=w*(pi/2)/np.sqrt(p)
        return [float(W@(z**k)) for k in (0,1,2)]

    def slope(n):
        a0,a1,a2=moments(1,c,n)
        b0,b1,b2=moments(4,9,n)
        r=b1/a1
        return (b2-r*a2)/(r*a0-b0)

    a=slope(64)
    print("slope vs. 32 point",a,slope(32))
    assert abs(a-slope(32))<5e-13
    length=50
    coarse=solution(y,length,32)
    dense=solution(y,length,64)
    err=check(dense,c)
    diff=np.max(np.linalg.norm(dense[::2]-coarse,axis=1))
    print('max. differences',diff)
    assert err<1.e-9 and diff<1.e-8
    ss=np.arange(len(dense))/64
    eta=dense[:,-1]
    h=ss-a*eta
    L=30
    idx=L*64
    u=a*eta-L
    G=ss-L
    xstar=eta[idx]
    ustar=u[idx]
    print("eta, u",xstar,ustar)
    print("u coarse",a*coarse[idx//2,-1]-L)
    assert abs(ustar-(a*coarse[idx//2,-1]-L))<1e-8
    assert np.max(abs(a*(eta[::2]-coarse[:,-1])))<1e-8
    assert np.all(np.diff(eta)>0)

    # Keep the simplification error in the drawing below .025 pt.
    def simplify(xy):
        if len(xy)<3: return xy
        dx,dy=xy[-1]-xy[0]
        dist=abs(dx*(xy[:,1]-xy[0,1])-dy*(xy[:,0]-xy[0,0]))/np.hypot(dx,dy)
        i=np.argmax(dist)
        if dist[i]<.025: return xy[[0,-1]]
        return np.vstack([simplify(xy[:i+1])[:-1],simplify(xy[i:])])

    out=[r"""\begin{figure}[htbp]
\centering
\begingroup\setlength{\unitlength}{1pt}\fontsize{9}{11}\selectfont
\definecolor{shax}{HTML}{1E3141}%
\definecolor{shline}{HTML}{80909B}%
\definecolor{shgrid}{HTML}{CCD6DC}%
\definecolor{shnavy}{HTML}{154D78}%
\definecolor{shtile}{HTML}{B54524}%
\definecolor{shteal}{HTML}{007864}%
\begin{picture}(430,147)%"""]
    def put(x,y,label,align='',color='shax'):
        align=f'[{align}]' if align else ''
        out.append(rf'\put({x:.2f},{y:.2f}){{\makebox(0,0){align}{{\color{{{color}}}{label}}}}}%')
    def line(points,color='shline',width=.6):
        xy=''.join(f'({x:.2f},{y:.2f})' for x,y in points)
        out.append(rf'{{\color{{{color}}}\linethickness{{{width}pt}}\polyline{xy}}}%')
    def marker(x,y):
        for col,d in [('white',6.3),('shtile',4.9)]:
            out.append(rf'\put({x:.2f},{y:.2f}){{\color{{{col}}}\circle*{{{d}}}}}%')
    def dash(x,y1,y2):
        if y1>y2:y1,y2=y2,y1
        for yy in np.arange(y1,y2,4.0):
            line([(x,yy),(x,min(yy+2.3,y2))],'shtile',.68)
    def tick(t):
        return '$'+f'{t:g}'.replace('.','{,}')+'$'

    def plot(x0,x1,xrng,yrng,xticks,yticks,series,xy0,color,ylabel,xlabel):
        y0,y1=27.,126.
        X=lambda x:x0+(x-xrng[0])/(xrng[1]-xrng[0])*(x1-x0)
        Y=lambda y:y0+(y-yrng[0])/(yrng[1]-yrng[0])*(y1-y0)
        for t in xticks:
            x=X(t)
            if x>x0:line([(x,y0),(x,y1)],'shgrid',.36)
            line([(x,y0),(x,y0-2.6)])
            put(x,y0-10,tick(t))
        for t in yticks:
            y=Y(t)
            if y>y0:line([(x0,y),(x1,y)],'shgrid' if t else 'shline',.36 if t else .68)
            put(x0-4.5,y,tick(t),'r')
        put(x0,139,ylabel,'l')
        put((x0+x1)/2,4.8,xlabel)
        line([(x0,y1),(x0,y0),(x1,y0)])
        xx,yy=series
        xx=np.r_[xrng[0],xx[(xx>xrng[0])&(xx<xrng[1])],xrng[1]]
        yy=np.interp(xx,*series)
        assert np.all(yy>=yrng[0]) and np.all(yy<=yrng[1])
        pts=simplify(np.column_stack([X(xx),Y(yy)]))
        for i in range(0,len(pts)-1,35): line(pts[i:i+36],color,1.08)
        x,y=X(xy0[0]),Y(xy0[1])
        dash(x,y,Y(0) if xy0[1] else y0)
        marker(x,y)

    plot(27,205,(0.,4.),(-1.,1.24),[0,1,2,3,4],[-1,-.5,0,.5,1],
         (eta,h),(xstar,-ustar),'shnavy',r'(а) \ $\ell(\eta)-a\eta$',r'Параметр $\eta$')
    plot(245,425,(-2.5,2.5),(-2.,3.2),[-2,-1,0,1,2],[-2,-1,0,1,2,3],
         (u,G),(ustar,0),'shteal',r'(б) \ $G_{30}(u)$',r'Поправка $u$')
    out.append(r"""\end{picture}%
\endgroup
\caption{Для геодезической на рис.~\ref{fig:geometry}а получим $a\approx11{,}86553$.
При $s=30$ имеем $\eta\approx2{,}58907$. В отмеченной точке левого графика
$\ell(\eta)-a\eta\approx-0{,}72073$. На правом графике этой же длине дуги
соответствует корень $u\approx0{,}72073$ уравнения $G_{30}(u)=0$.
Для построения графиков мы проинтегрировали~\eqref{ode} совместно с
$\dif\eta/\dif s=1/P$.}
\label{fig:shift}
\end{figure}
""")
    (folder/'shift.tex').write_text('\n'.join(out),encoding='utf-8')
