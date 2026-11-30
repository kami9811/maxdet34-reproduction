"""Exact threshold for the cubic trace score d^T A d - 2s triangles."""
from fractions import Fraction as F
from math import isqrt
from blocks import logbox,up
from functools import cache
@cache
def minimum(s,e,d2,theta,delta):
    rho=theta**2/((16+s)*(50-s))
    minlog=-logbox(1/rho)[1]
    # A has spectral radius >= |lambda_min(A)|, so -lambda_min(A)<=sqrt(e).
    root=F(isqrt(e*10**8)+1,10**4)
    eigcap=16+2*min(delta,root)
    coupling=F(4*d2,s)-F(16*e*e,s*s)
    z=(-F(4*e,s)-coupling/eigcap)/(16+s)
    t1=F(4*e,s)
    t2=8*e-F(8*d2,s)+F(16*e*e,s*s)
    residue=-F(48*e*d2,s*s)+F(64*e**3,s**3)
    ordinary=z-z*z/2+z**3/3+t1/16-t2/512+residue/12288
    return up((minlog-ordinary)*12288*s/24)

def table(s,e,theta,path):
    with open(path,'w') as f:
        for d in range(1,min((s-1)//2,e)+1):
            for d2 in range(2*((4*e*e+s-1)//s//2),2*e*d+1,2):
                print(d,d2,minimum(s,e,d2,theta,d),file=f)
