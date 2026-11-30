"""Adaptive upper Hermite certificate for the third spectral moment of S."""
from functools import cache
from fractions import Fraction as F
from math import sqrt
from blocks import bounds,logbox
from gaussscore import cubics
@cache
def fullmoment(s,theta):
    old,old_edges,w=bounds(s,theta)
    target=-logbox(1/((theta*theta)/((16+s)*(50-s))))[1]+logbox(F(16+s,16))[0]
    for T in range(old+1):
        variance=s-1
        skew=s-2-12*T/(s*variance)
        spread=sqrt(skew*skew+4*variance)
        lo=round((1+(skew-spread)/2)*4)
        hi=round((1+(skew+spread)/2)*4)
        if lo<=-64 or hi<=lo:continue
        (c0,c1,c2,c3),err=cubics(lo,hi)
        if c3<=0:continue
        value=s*(c0+err)+F(s,16)*c1+F(s*s,256)*c2+F(s**3-12*T,4096)*c3
        if value<target:
            return T-1,3*(T-1)//s,w
    return old,old_edges,w
if __name__=='__main__':
    import sys
    theta=F(sys.argv[1]) if len(sys.argv)>1 else F(32)
    for s in range(9,26):
        if bounds(s,theta):
            print(s,bounds(s,theta),fullmoment(s,theta))
