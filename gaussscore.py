"""Upper Hermite quadrature for log determinant on 1-perpendicular.

At rational interpolation nodes a,b > -1 the cubic matching log(1+x) and
its derivative at both nodes is a global upper bound. The choice of nodes
is only an optimization; each resulting decision uses exact rational bounds.
"""
from fractions import Fraction as F
from math import sqrt,isqrt
from functools import cache
from blocks import logbox,up
from scorecut import minimum
scale=10**15
@cache
def node_log(v):
    x=1+v
    if x>=1:u,vv=logbox(x)
    else:
        l,h=logbox(1/x);u,vv=-h,-l
    return F((u*scale).__floor__(),scale),F((vv*scale).__ceil__(),scale)
@cache
def cubics(k,l):
    a=F(k,64);b=F(l,64);d=b-a
    da=1/(1+a);db=1/(1+b)
    def coeff(f,g):
        v=(g-f-da*d)/d**2
        w=(db-da-2*d*v)/d**2
        return (f-a*da+a*a*v-a*a*b*w,da-2*a*v+(2*a*b+a*a)*w,
                v-(2*a+b)*w,w)
    vlist=[coeff(f,g)for f in node_log(a)for g in node_log(b)]
    c=vlist[0]
    # All feasible eigenvalues x of -2PAP/16 have |x|<2 at s <=25.
    error=sum(max(abs(t[j]-c[j])for t in vlist)*2**j for j in range(4))
    return c,error
@cache
def cutoff(s,e,d2,th,d):
    score=minimum(s,e,d2,th,d)
    k=s-1
    if k<=1 or d2*s<4*e*e:return score
    root=F(isqrt(e*10**8)+1,10**4)
    z=(-F(4*e,s)-(F(4*d2,s)-F(16*e*e,s*s))/(16+2*min(d,root)))/(16+s)
    # z is nonpositive, and these four terms majorize log(1+z).
    face=z-z*z/2+z**3/3-z**4/4
    rho=th**2/((16+s)*(50-s));minlog=-logbox(1/rho)[1]
    t1=F(4*e,16*s);t2=(8*e-F(8*d2,s)+F(16*e*e,s*s))/256
    cbase=(-F(48*e*d2,s*s)+F(64*e**3,s**3))/4096
    cdel=F(24,s*4096)
    mean=t1/k;variance=t2/k-mean**2
    if variance<=0:return score
    for t in range(4):
        t3=cbase+cdel*score
        skew=float((t3/k-3*mean*t2/k+2*mean**3)/variance)
        delta=sqrt(skew*skew+4*float(variance))
        lo=max(-62,min(100,round((float(mean)+(skew-delta)/2)*64)))
        hi=max(lo+1,min(114,round((float(mean)+(skew+delta)/2)*64)))
        (p0,p1,p2,p3),err=cubics(lo,hi)
        if p3<=0:break
        offset=face+k*(p0+err)+p1*t1+p2*t2+p3*cbase
        newscore=up((minlog-offset)/(p3*cdel))
        if newscore<=score:break
        score=newscore
    return score

def table(s,e,theta,path):
    with open(path,'w') as f:
        for d in range(1,min((s-1)//2,e)+1):
            for d2 in range(2*((4*e*e+s-1)//s//2),2*e*d+1,2):
                print(d,d2,cutoff(s,e,d2,theta,d),file=f)
