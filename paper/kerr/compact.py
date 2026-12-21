"""Replay the binary64 Fourier calculation for Appendix A."""

import argparse
import hashlib
from importlib.util import module_from_spec, spec_from_file_location
import math
from math import sin, cos, pi, sqrt, hypot, atan2
from pathlib import Path
import sys
from types import ModuleType

import numpy as np
from numba import njit


def elliptic(checkout):
    """Use only the pinned FEW elliptic module and its CPU JIT settings."""
    path = checkout / "src/few/numerics/elliptic.py"
    source = path.read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(source).hexdigest() != "2bbbde1811d065d74a6ad35d16c64fa47da04743e9120201c39008c6539753bc":
        raise ValueError(f"{path} differs from FEW 0a3a2752")

    # FEW's relative import requests its CPU decorator. Use a private name
    # so the adapter never shadows an installed copy of few.
    spec = spec_from_file_location("_kerr_replay.numerics.elliptic", path)
    module = module_from_spec(spec)
    cpu = ModuleType("_kerr_replay.core.jit")
    cpu.jit = njit
    if cpu.__name__ in sys.modules:
        raise ImportError(f"{cpu.__name__} already in use")
    sys.modules[cpu.__name__] = cpu
    try:
        spec.loader.exec_module(module)
    finally:
        del sys.modules[cpu.__name__]
    return module


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path, help="FEW checkout at 0a3a2752")
    parser.add_argument("--nodes", type=int, choices=(256, 1024), default=256)
    args = parser.parse_args()
    ell = elliptic(args.checkout)
    N = args.nodes
else:
    from few.numerics import elliptic as ell
    N = 256

# Reused, orbit-independent transform plan. Only real samples are transformed.
TW=np.array([complex(cos(2*pi*j/N),-sin(2*pi*j/N)) for j in range(N//2)])
TW[0]=1+0j
TW[N//4]=-1j


@njit
def fft(v):
    j=0
    for i in range(1,N):
        bit=N//2
        while j & bit:
            j^=bit
            bit//=2
        j^=bit
        if j>i:v[i],v[j]=v[j],v[i]
    n=2
    while n<=N:
        h=n//2
        for off in range(0,N,n):
            for k in range(h):
                a=v[off+k]
                b=TW[k*(N//n)]*v[off+k+h]
                v[off+k]=a+b
                v[off+k+h]=a-b
        n*=2


@njit
def stable(a,p,e,x):
    # y=L/(x*E), beta=(1-E^2)/E^2. Derived by eliminating the two
    # smallest roots of the radial quartic with Vieta relations.
    u=(1-e)*(1+e)
    t=(1-x)*(1+x)
    h=1-a*a*t/p
    g=a*a*t*(1-a*a/p)
    b=u/p
    divisor=1-b+b*b/p*g
    w=(a*a*(1+t)-p-(4-u)/p*g-a**4*u*t/p**2)/divisor
    D=(4-u)/p+w*b*b/p
    A=(1-a*a*u*t/p**2)-h*D
    B=a*x*D
    C=p-w*b+a*a*D
    y=C/(sqrt(B*B+A*C)+B) if B>=0 else (sqrt(B*B+A*C)-B)/A
    beta=(b-(b*b/p)*(h*y*y-2*a*x*y+a*a))/divisor
    gamma=1+beta
    E=1/sqrt(gamma)
    delta=beta/gamma
    Q=t*(a*a*beta+y*y)/gamma
    L=x*(y*E)
    s=2*((y*x-a)**2+(1-a*a/p)*t*(a*a*beta+y*y))/(beta*p**2/u)
    r3=(s+sqrt(s*s-4*a*a*Q*u/(p*p*delta)))/2
    r4=a*a*Q*u/(p*p*delta*r3)
    return E,L,Q,delta,r3,r4


@njit
def coeff(v,f,scale,trim):
    # Omit the Nyquist mode.
    a=np.empty(N//2-1,np.float64)
    for j in range(a.size):a[j]=(v[j+1].real*(2./N)/f)/(j+1)
    if trim:
        # Absolute budget per discarded finite tail, measured as phase
        # before implicit inversion. Not a bound on the final phase error.
        budget=0.5*2.220446049250313e-16*scale
        count=a.size
        while count>0 and abs(a[count-1])<=budget:
            budget-=abs(a[count-1])
            count-=1
        return a[:count].copy()
    return a


@njit
def fourier(a,q):
    # Evaluate sum a_k sin(k*q) and its derivative via complex Horner.
    s,c=sin(q),cos(q)
    v=0.+0.j
    d=0.+0.j
    z=complex(c,s)
    for j in range(a.size-1,-1,-1):
        v=(v+a[j])*z
        d=(d+(j+1)*a[j])*z
    return v.imag,d.real


@njit
def query(P,state,pr,pz,pp):
    ar,az,b,orr,oz,op,_=state
    lo,hi=-b,b
    u=0.
    for j in range(128):
        r,z=pr-orr*u,pz-oz*u
        dr,vr=fourier(ar,r)
        dz,vz=fourier(az,z)
        g=(u-dr)-dz
        slope=1.+orr*vr+oz*vz
        if abs(g)<=8*2.220446049250313e-16*max(1.,abs(u)):
            return r,z,pp-op*u
        if g>0:hi=u
        else:lo=u
        nxt=u-g/slope if slope>0 else math.inf
        if not lo<nxt<hi:
            nxt=(lo+hi)/2
            # A rounded midpoint equal to either endpoint can otherwise
            # produce an alternating pair of adjacent floating-point numbers.
            if nxt==lo or nxt==hi:return r,z,pp-op*u
        if nxt==u:return r,z,pp-op*u
        u=nxt
    raise ValueError('inversion failed')


@njit
def setup(P):
    a,p,e,x=P
    if not (0. < abs(x) < 1. and 0. < e < 1. and p>0. and 0.<=a<1.):
        raise ValueError("regular eccentric inclined bound orbit required, x must be nonzero")
    E,L,Q,delta,r3,r4=stable(a,p,e,x)
    r1,r2=p/(1-e),p/(1+e)
    zm=sqrt((1-x)*(1+x))
    h0=L/x
    beta=a*a*delta
    zp2=beta+h0*h0
    zp=sqrt(zp2)
    mr=(r1-r2)*(r3-r4)/((r1-r3)*(r2-r4))
    mz=(beta*zm*zm)/zp2
    Kr=ell.EllipK(sqrt(mr))
    Kz=ell.EllipK(sqrt(mz))
    ur=(pi/(2*Kr))*sqrt(delta*(r1-r3)*(r2-r4))
    uz=(pi/(2*Kz))*zp
    radial=np.empty(N,np.complex128)
    polar=np.empty(N,np.complex128)
    azr=np.empty(N,np.complex128)
    azz=np.empty(N,np.complex128)
    # Share the nodes and elliptic functions for the two pairs of primitives.
    radii=np.empty(N//2+1)
    for j in range(N//4+1):
        sn=ell.Jacobi_sn(2*Kr*(j/N),mr,1e-15)
        h=(r1-r2)*sn*sn
        radii[j]=(r2*(r1-r3)-r3*h)/((r1-r3)-h)
        if j<N//4:
            y=h/(r2-r4)
            radii[N//2-j]=(r1+r4*y)/(1+y)
    for j in range(N//2+1):
        r=radii[j]
        b=r*r+a*a
        radial[j]=radial[(N-j)%N]=b*(E*b-a*L)/(b-2*r)
        azr[j]=azr[(N-j)%N]=a*(2*r*E-a*L)/(b-2*r)
    for j in range(N//4+1):
        z=zm*ell.Jacobi_sn(Kz*(1-4*(j/N)),mz)
        k=(N//2-j)%(N//2)
        polar[j]=polar[k]=a*L-a*a*E*(1-z*z)
        azz[j]=azz[k]=-x*beta/(sqrt(zp2-beta*z*z)+h0)
    for j in range(N//2):
        polar[j+N//2]=polar[j]
        azz[j+N//2]=azz[j]
    fft(radial)
    fft(polar)
    fft(azr)
    fft(azz)
    gam=(radial[0].real+polar[0].real)/N
    # The elementary polar angle advances by sign(x)*2pi per cycle.
    # Averaging the smooth remainder avoids Pi(1-x*x,k) near its pole.
    up=math.copysign(uz,x)+(azr[0].real+azz[0].real)/N
    scale=gam/max(abs(up),uz,ur)
    cr=coeff(radial,ur,scale,True)
    cz=coeff(polar,uz,scale,True)
    bound=(np.abs(cr).sum()+np.abs(cz).sum())*(1.+1e-12)
    clock=(cr,cz,bound,ur/gam,uz/gam,up/gam,(r1,r2,r3,zm,mr,mz,Kr,Kz))
    return clock,coeff(azr,ur,1.,True),coeff(azz,uz,1.,True)


@njit
def polar_angles(q,x,zm,mz,Kz):
    # Work about the nearest turning point, not at an argument close to K.
    # sin chi and cos chi have the same normalizing divisor dn, which
    # cancels from both atan2 evaluations. This also keeps theta at t=0.
    s,c=sin(q),cos(q)
    sign=1. if c>=0. else -1.
    u,v=sign*s,abs(c)
    arg=atan2(u,v)*(2*Kz/pi)
    am=ell.Jacobi_am(arg,mz,1e-15)
    sc=sqrt(1.-mz)*sin(am)
    cc=cos(am)
    theta=atan2(hypot(sc,x*cc),sign*zm*cc)
    diff=atan2(sc*v-abs(x)*cc*u,sc*u+abs(x)*cc*v)
    return theta,(diff if x>0. else -diff)


@njit
def one(P,data,t):
    clock,ar,az=data
    wr,wz,wp=clock[3],clock[4],clock[5]
    qr,qz,qphi=query(P,clock,wr*t,wz*t,wp*t)
    r1,r2,r3,zm,mr,mz,Kr,Kz=clock[6]
    sn=ell.Jacobi_sn(qr*Kr/pi,mr)
    h=(r1-r2)*sn*sn
    r=(r2*(r1-r3)-r3*h)/((r1-r3)-h)
    theta,diff=polar_angles(qz,P[3],zm,mz,Kz)
    phi=qphi+(fourier(ar,qr)[0]+fourier(az,qz)[0]+diff)
    return r,theta,phi


@njit
def batch(P,state,ts,out):
    for j in range(len(ts)):
        out[j,0],out[j,1],out[j,2]=one(P,state,ts[j])


def replay():
    from check import measurements, rows

    samples = measurements("ecc")
    label = "compact1024" if N == 1024 else "compact"
    if N == 256:
        samples.update(measurements("forward"))
    track = {(r["id"], int(r["j"])): float(r["t"]) for r in rows("reference")}
    matches = total = 0
    peak = np.zeros(3)
    for row in rows("orbits"):
        name = row["id"]
        if N == 1024 and not name.startswith("S"):
            continue
        P = tuple(float(row[k]) for k in ("a", "p", "e", "xI"))
        ts = np.array([track[name, j] for j in range(128)])
        ref = np.array([samples[label, name, j] for j in range(128)])
        if not np.array_equal(ts, ref[:, 0]):
            raise ValueError(f"Different sample times on {name}")
        out = np.empty((len(ts), 3))
        batch(P, setup(P), ts, out)
        if not np.isfinite(out).all():
            raise ArithmeticError(f"Nonfinite coordinates on {name}")
        matches += np.count_nonzero(np.all(out == ref[:, 1:], axis=1))
        total += len(ts)
        peak = np.maximum(peak, np.max(np.abs(out - ref[:, 1:]), axis=0))
    print(f"{N} nodes, {matches}/{total} identical coordinate triples")
    print("Maximum absolute changes in r, theta, phi", peak)
    if matches != total:
        raise SystemExit("Results differ from the recorded binary64 build")


if __name__ == "__main__":
    replay()
