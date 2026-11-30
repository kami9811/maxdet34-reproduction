from fractions import Fraction as F
from functools import cache
from math import isqrt
def upper(s,e,d2):
 # Block is 16I+J-2A; compress perpendicular to 1. All fractional comparisons exact.
 g=16+s-F(4*e,s);m=s-1;mu=16+F(4*e,s*m)
 var=8*e-F(8*d2,s)+F(16*(s-2)*e*e,m*s*s)
 coupling=F(4*d2,s)-F(16*e*e,s*s)
 if var<0 or coupling<0:return 0
 d=10**8;x=var/(m*(m-1));l=isqrt(x.numerator*d*d//x.denominator);lo=F(l,d);hi=F(l+1,d)
 largest=mu+(m-1)*hi
 return (g-coupling/largest)*largest*(mu-lo)**(m-1)
@cache
def degreecut(s,e,th):
 goal=th**2*16**(s-1)/(50-s);maximum=(s-1)//2
 for d2 in range((4*e*e+s-1)//s,2*maximum*e+1):
  if d2%2==0 and upper(s,e,d2)>=goal:return d2
 return 10**8
@cache
def taylormin(s,e,th,delta):
 from blocks import logbox
 Ls=(16+s)*(50-s);rho=th*th/Ls
 _,lbox=logbox(1/rho);minlog=-lbox
 for d2 in range((4*e*e+s-1)//s,2*delta*e+1):
  if d2%2:continue
  z=(-F(4*e,s)- (F(4*d2,s)-F(16*e*e,s*s))/(16+2*delta))/(16+s)
  t1=F(4*e,s);t2=8*e-F(8*d2,s)+F(16*e*e,s*s)
  t3=F(24*delta*d2,s)-F(48*e*d2,s*s)+F(64*e**3,s**3)
  if z-z*z/2+z**3/3+t1/16-t2/512+t3/12288>=minlog:return d2
 return 10**8
