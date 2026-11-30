"""Independent rational verification of all seventeen negative-triple budgets.

The two rational interpolation nodes are selected numerically but all acceptance
decisions use rational cardinal Hermite polynomials and finite atanh sums.
"""
from fractions import Fraction as F
from math import sqrt,comb
from functools import cache
B=(1,29,52,74,94,113,131,146,159,167,171,169,158,139,109,64,4)
@cache
def log_bounds(v):
    assert v>0
    if v<1:
        a,b=log_bounds(1/v)
        return -b,-a
    y=(v-1)/(v+1)
    total=sum(2*y**(2*k+1)/(2*k+1) for k in range(18))
    return total,total+2*y**37/(37*(1-y*y))
def upper_log(sf,lo,hi):return sf*(hi if sf>0 else lo)
def certify(n,T):
    m=[F(n),F(n,16),F(n*n,256),F(n**3-12*T,4096)]
    v=n-1;b=n-2-12*T/(n*v);e=sqrt(b*b+4*v)
    a=F(round(32*(1+(b-e)/2)),512);c=F(round(32*(1+(b+e)/2)),512)
    span=c-a
    u=[sum(comb(k,j)*(-a)**(k-j)*m[j] for j in range(k+1))/span**k for k in range(4)]
    fa=2*u[3]-3*u[2]+u[0];fc=3*u[2]-2*u[3]
    upper=upper_log(fa,*log_bounds(1+a))+upper_log(fc,*log_bounds(1+c))
    upper+=span*((u[3]-2*u[2]+u[1])/(1+a)+(u[3]-u[2])/(1+c))
    target=log_bounds(F(64,50-n))[0]
    assert -1<a<c and upper<target
    # c3=(2f(a)-2f(c)+(c-a)(f'(a)+f'(c)))/(c-a)^3 is positive by strict
    # convexity of the derivative of log(1+x), so higher T only decreases the bound.
    ca=log_bounds(1+a);cc=log_bounds(1+c)
    assert 2*ca[0]-2*cc[1]+span*(1/(1+a)+1/(1+c))>0
    return a,c,int((target-upper)*10**9)
if __name__=='__main__':
    for n,ts in enumerate(B,9):
        a,c,gap=certify(n,ts+1)
        print(n,ts,'nodes',a,c,'strict rational log gap >=',gap,'/ 1e9')
