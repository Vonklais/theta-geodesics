// Cartesian extrapolation comparator used in Table 3.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace ode {
using Vec = std::array<double,3>;
struct Result { Vec x,v; int steps; bool ok; };

namespace detail {
struct State {
    double x,y,z,u,v,w;
    friend State operator+(const State& a,const State& b) {
        return {a.x+b.x,a.y+b.y,a.z+b.z,a.u+b.u,a.v+b.v,a.w+b.w};
    }
    friend State operator-(const State& a,const State& b) {
        return {a.x-b.x,a.y-b.y,a.z-b.z,a.u-b.u,a.v-b.v,a.w-b.w};
    }
    friend State operator*(double s,const State& a) {
        return {s*a.x,s*a.y,s*a.z,s*a.u,s*a.v,s*a.w};
    }
};
inline double sq(double x) {return x*x;}
struct System {
    double d,e,f,r;
    explicit System(const Vec& a) : d(1/sq(a[0])), e(1/sq(a[1])), f(1/sq(a[2])), r(a[2]) {}
    State rhs(const State& q) const {
        const double a=d*q.x,b=e*q.y,c=f*q.z;
        const double t=-(d*sq(q.u)+e*sq(q.v)+f*sq(q.w))/(sq(a)+sq(b)+sq(c));
        return {q.u,q.v,q.w,t*a,t*b,t*c};
    }
    void project(State& q) const {
        const double a=d*q.x,b=e*q.y,c=f*q.z;
        double l=1/std::sqrt(a*q.x+b*q.y+c*q.z);
        q.x*=l; q.y*=l; q.z*=l;
        const double t=(a*q.u+b*q.v+c*q.w)/(sq(a)+sq(b)+sq(c));
        q.u-=t*a; q.v-=t*b; q.w-=t*c;
        l=1/std::sqrt(sq(q.u)+sq(q.v)+sq(q.w));
        q.u*=l; q.v*=l; q.w*=l;
    }
    double scale(const State& q) const {
        return std::min(r,std::sqrt((sq(d*q.x)+sq(e*q.y)+sq(f*q.z))/
                                     (sq(d*q.u)+sq(e*q.v)+sq(f*q.w))));
    }
    double norm(const State& q) const {
        return std::max(std::max(std::abs(q.x),std::max(std::abs(q.y),std::abs(q.z)))/r,
                        std::max(std::abs(q.u),std::max(std::abs(q.v),std::abs(q.w))));
    }
};

inline void advance(State& q,State& carry,const State& increment) {
    const State change=increment-carry, next=q+change;
    carry=(next-q)-change;
    q=next;
}
inline State midpoint(const System& sys,const State& q,const State& start,double H,int n) {
    // All stages use displacements from q, not absolute coordinates.
    const double h=H/n;
    State even{},odd=h*start;
    for (int i=2;i<n;i+=2) {
        even=even+(2*h)*sys.rhs(q+odd);
        odd=odd+(2*h)*sys.rhs(q+even);
    }
    even=even+(2*h)*sys.rhs(q+odd);
    return 0.5*(even+odd+h*sys.rhs(q+even));
}

constexpr int levels=10;
constexpr int count[levels]={2,4,6,8,12,16,24,32,48,64};
struct Coeff {
    double factor[levels][levels]{};
    int work[levels]{};
    constexpr Coeff() {
        for(int k=0;k<levels;++k) {
            work[k]=count[k]+(k?work[k-1]:1);
            for (int j=1;j<=k;++j) {
                int a=count[k]*count[k],b=count[k-j]*count[k-j];
                factor[k][j]=double(b)/(a-b);
            }
        }
    }
};
inline constexpr Coeff coeff{};

inline int gbs(const System& sys,State& q,double distance,double tol,bool projection) {
    const double sign=distance<0?-1.:1.;
    const double length=std::abs(distance);
    double t=0,tc=0;
    int order=std::clamp(int(0.45*(-std::log10(tol))+0.5),2,levels-2);
    double h=0.45*sys.scale(q);
    int steps=0;
    State carry{};
    for(int tries=0;t<length && tries<2000000;++tries) {
        const double left=length-t;
        h=std::min(h,left);
        if(!(t+h>t))return -1;
        const State start=sys.rhs(q);
        State table[levels];
        double besth=0,bestcost=std::numeric_limits<double>::infinity();
        int best=order;
        bool accepted=false;
        for(int k=0;k<=order+1;++k) {
            State y=midpoint(sys,q,start,h*sign,count[k]),err{};
            for(int j=1;j<=k;++j) {
                err=coeff.factor[k][j]*(y-table[j-1]);
                table[j-1]=y;
                y=y+err;
            }
            table[k]=y;
            if(k==0)continue;
            // Last extrapolation correction is an estimate of the embedded
            // error of order 2*k. Estimate work per unit length at each order.
            const double error=sys.norm(err)/tol;
            if(!std::isfinite(error))break;
            const double factor=std::clamp(0.86*std::pow(std::max(1e-32,error),-1./(2*k+1)),0.12,4.0);
            if(k>=2 && factor>0.12 && coeff.work[k]/factor < bestcost) {
                bestcost=coeff.work[k]/factor;
                besth=h*factor;
                best=k;
            }
            if(k>=order-1 && error<=1.) {
                advance(q,carry,y);
                if(projection) {sys.project(q); carry={};}
                ++steps;
                if(h==left)return steps;
                double change=h-tc,tn=t+change;
                tc=(tn-t)-change;
                t=tn;
                if(best==k && k<levels-2 && error>0.03) {
                    order=k+1;
                    h=besth*(double(coeff.work[k+1])/coeff.work[k]);
                } else {
                    order=std::clamp(best,2,levels-2);
                    h=besth>0 ? besth : h*factor;
                }
                h=std::min(h,1.5*sys.r);
                accepted=true;
                break;
            }
            if(k>=order-1 && error>1e6)break;
        }
        if(!accepted) {
            h=besth>0 ? std::min(0.75*h,besth) : 0.25*h;
            order=std::clamp(best,2,levels-2);
        }
    }
    return t>=length?steps:-1;
}

}

inline Result solve(bool projection,const Vec& axes,const Vec& x,const Vec& v,double s,double tol) {
    detail::System system(axes);
    detail::State q{x[0],x[1],x[2],v[0],v[1],v[2]};
    system.project(q);
    int steps=-1;
    if(tol>0 && std::isfinite(tol) && std::isfinite(s)) {
        steps=detail::gbs(system,q,s,tol,projection);
    }
    return {{q.x,q.y,q.z},{q.u,q.v,q.w},steps,steps>=0 && std::isfinite(q.x) &&
        std::isfinite(q.y) && std::isfinite(q.z) && std::isfinite(q.u) &&
        std::isfinite(q.v) && std::isfinite(q.w)};
}
}
