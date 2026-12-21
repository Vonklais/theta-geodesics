"""Check the archived coordinates by independent integration, in units G = M = c = 1.

See Lynch & Burke, arXiv:2411.04955, Eqs. (4)–(9), (16), (17), (22).
The unknowns are the unwrapped radial and polar anomalies.
"""
from bisect import bisect_right
from functools import lru_cache

import gmpy2 as g
from gmpy2 import mpfr as R, sqrt, cos

from check import rows


@lru_cache(None)
def gauss(n):
    assert n%2==0
    pairs=[]
    for j in range(n//2):
        x=cos(g.const_pi()*(4*j+3)/(4*n+2))
        for _ in range(24):
            p0,p1=R(1),x
            for k in range(2,n+1):
                p0,p1=p1,((2*k-1)*x*p1-(k-1)*p0)/k
            dp=n*(p0-x*p1)/(1-x*x)
            step=p1/dp
            x-=step
            if abs(step)<g.exp2(6-g.get_context().precision):break
        else: raise ArithmeticError('Gauss rule did not converge')
        w=1/((1-x*x)*dp*dp)
        pairs.extend([((1-x)/2,w),((1+x)/2,w)])
    return sorted(pairs)


def constants(a,p,e,x):
    # Solve the two radial turning conditions for (E,L_z).
    # In the polar turning condition the Carter constant is Q, not C.
    z2=1-x*x
    rp,ra=p/(1+e),p/(1-e)
    def values(r,E,L):
        A=r*r+a*a
        B=E*A-a*L
        d=A-2*r
        b=L-a*E
        Q=z2*(a*a*(1-E*E)+L*L/(x*x))
        return (B*B-d*(r*r+Q+b*b), 2*(B*A+d*(z2*a*a*E+a*b)),
                -2*(a*B+d*(z2*L/(x*x)+b)))
    E,L=R('0.96'),x*sqrt(p)
    for _ in range(30):
        f,h,k=values(rp,E,L)
        b,m,n=values(ra,E,L)
        det=h*n-k*m
        dE=(f*n-k*b)/det
        dL=(h*b-f*m)/det
        E-=dE
        L-=dL
        if max(abs(dE),abs(dL)) < g.exp2(16-g.get_context().precision):break
    else: raise ArithmeticError('Turning conditions did not converge')
    beta=a*a*(1-E*E)
    zp2=beta+L*L/(x*x)
    Q=z2*zp2
    total=2/(1-E*E)-ra-rp
    product=a*a*Q/((1-E*E)*ra*rp)
    r3=(total+sqrt(total*total-4*product))/2
    r4=product/r3
    assert 0<E<1 and x*L>0 and ra>rp>r3>r4>0 and rp>1+sqrt(1-a*a)
    assert max(abs(values(r,E,L)[0]) for r in (rp,ra,r3,r4))<g.exp2(50-g.get_context().precision)
    return E,L,Q,beta,zp2,r3,r4


def integrate(fn,t,delta,rule):
    A=B=C=R(0)
    for node,w in rule:
        u,v,h=fn(cos(t+delta*node))
        A+=w*u
        B+=w*u*v
        C+=w*u*h
    return delta*A,delta*B,delta*C


class Primitive:
    def __init__(self,fun,n,order):
        self.fn=fun
        self.n=n
        self.step=2*g.const_pi()/n
        self.rule=gauss(order)
        h=k=l=R(0)
        self.A=[h]
        self.B=[k]
        for j in range(n):
            dh,dk,dl=integrate(fun,self.step*j,self.step,self.rule)
            h+=dh
            k+=dk
            l+=dl
            self.A.append(h)
            self.B.append(k)
        self.freq=2*g.const_pi()/h
        self.T=k/h
        self.V=l/h

    def approximate(self,lam):
        # Linear interpolation of a monotone Mino-time map, for a seed only.
        turns=int(g.floor(lam/self.A[-1]))
        local=lam-turns*self.A[-1]
        j=max(0,min(self.n-1,bisect_right(self.A,local)-1))
        f=(local-self.A[j])/(self.A[j+1]-self.A[j])
        return (turns*self.n+j+f)*self.step,turns*self.B[-1]+self.B[j]+f*(self.B[j+1]-self.B[j])

    def exact(self,x):
        j=int(g.rint(x/self.step))
        turns,k=divmod(j,self.n)
        a=j*self.step
        dh,dk,_=integrate(self.fn,a,x-a,self.rule)
        w,T,_=self.fn(cos(x))
        return turns*self.A[-1]+self.A[k]+dh,turns*self.B[-1]+self.B[k]+dk,w,T


def inverse(r,z,t):
    if not t:return R(0),R(0),R(0)
    # Search on linearly interpolated primitives for a reliable initial seed.
    lo,hi=R(0),12*r.A[-1]
    assert r.approximate(hi)[1]+z.approximate(hi)[1]>t
    for _ in range(24):
        lam=(lo+hi)/2
        psi,b=r.approximate(lam)
        chi,d=z.approximate(lam)
        if b+d<t:lo=lam
        else:hi=lam
    for _ in range(12):
        A,B,wr,Tr=r.exact(psi)
        C,D,wz,Tz=z.exact(chi)
        f=A-C
        h=B+D-t
        assert Tr+Tz>0
        if max(abs(f),abs(h))<g.exp2(39-g.get_context().precision):
            return psi,chi,A
        psi-=(h+Tz*f)/(wr*(Tr+Tz))
        chi-=(h-Tr*f)/(wz*(Tr+Tz))
    raise ArithmeticError('Newton did not converge')


class Azimuth:
    """Integrate the radial or polar part of d(phi)/d(lambda)."""
    def __init__(self,prim):
        self.p=prim
        total=R(0)
        self.table=[total]
        for j in range(prim.n):
            total+=integrate(prim.fn,j*prim.step,prim.step,prim.rule)[2]
            self.table.append(total)

    def at(self,x):
        p=self.p
        j=int(g.rint(x/p.step))
        turns,k=divmod(j,p.n)
        a=p.step*j
        return (turns*self.table[-1]+self.table[k]+
                integrate(p.fn,a,x-a,p.rule)[2])


class DirectPolar:
    """Integrate the polar derivative on panels that grow away from a turn."""
    def __init__(self,fun,x,order):
        self.rule=gauss(order)
        self.pi=g.const_pi()
        self.fn=fun
        self.t=[R(0)]
        self.A=[R(0)]
        while self.t[-1]<self.pi/2:
            t=self.t[-1]
            end=min(self.pi/2,t+(abs(x)+t)/2)
            v=integrate(fun,t,end-t,self.rule)[2]
            self.t.append(end)
            self.A.append(self.A[-1]+v)

    def at(self,x):
        j=int(g.rint(x/self.pi))
        y=x-j*self.pi
        k=max(0,min(len(self.t)-2,bisect_right(self.t,abs(y))-1))
        v=self.A[k]+integrate(self.fn,self.t[k],abs(y)-self.t[k],self.rule)[2]
        return 2*j*self.A[-1]+(v if y>=0 else -v)


def build(inputs,bits,n,order,pole_order):
    g.get_context().precision=bits
    gauss.cache_clear()
    a,p,e,x=par=tuple(R(float(v)) for v in inputs)
    E,L,Q,beta,zp2,r3,r4=constants(*par)
    z2=1-x*x
    fac=(1-e*e)/(1-E*E)
    def radial(c):
        d=1+e*c
        r=p/d
        A=r*r+a*a
        H=(E*A-a*L)/(A-2*r)
        w=sqrt(fac/((p-r3*d)*(p-r4*d)))
        return w,A*H,a*H
    def polar(c):
        zsq=z2*c*c
        w=1/sqrt(zp2-beta*zsq)
        return w,a*L-a*a*E*(1-zsq),L/(1-zsq)-a*E
    if pole_order:
        r=Primitive(radial,n if e<=.96875 else 2*n,order)
        z=Primitive(polar,n,order)
        zp=DirectPolar(polar,x,pole_order)
    else:
        r=Primitive(radial,n,order)
        z=Primitive(polar,n*(3 if abs(x)<R('.25') else 1),order)
        zp=Azimuth(z)
    rp=Azimuth(r)
    dt=20*g.const_pi()/(127*(r.freq/(r.T+z.T)))
    track=[]
    for j in range(128):
        t=R(float(j*dt))
        psi,chi,_=inverse(r,z,t)
        radius=p/(1+e*cos(psi))
        height=sqrt(1-x*x)*cos(chi)
        track.append((t,radius,height,rp.at(psi)+zp.at(chi)))
    return track


def main():
    if not __debug__:
        raise RuntimeError('Run without -O to retain verification checks')
    archived={(row['id'],int(row['j'])):row for row in rows('reference')}
    for orbit in rows('orbits'):
        key=orbit['id']
        inputs=[orbit[k] for k in ('a','p','e','xI')]
        if key.startswith('S'):
            low=build(inputs,192,192,20,36)
            high=build(inputs,288,288,30,52)
        else:
            low=build(inputs,172,128,16,0)
            high=build(inputs,260,192,24,0)
        change=R(0)
        for j,(u,v) in enumerate(zip(low,high,strict=True)):
            row=archived.pop((key,j))
            if u[0]!=v[0] or float(row['t'])!=v[0]:
                raise ValueError(f'{key} sample {j} has a different time')
            for k,field in enumerate(('r','z','phi'),1):
                change=max(change,abs(u[k]-v[k]))
                if R(format(v[k],'.44g'))!=R(row[field]):
                    raise ValueError(f'{key} sample {j} differs in {field}')
        print(f'{key}  max change {change:.4g}',flush=True)
        if change>=R('3e-41'):
            raise ArithmeticError(f'{key} exceeds the reported refinement difference')
    if archived:
        raise ValueError('Unmatched reference samples')


if __name__=='__main__':
    main()
