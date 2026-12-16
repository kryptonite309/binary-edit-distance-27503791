"""Exact rational bounds for logarithms, and an optional contraction correction."""
from fractions import Fraction as F
import sys
def enclosure(y,n=24):
    if y<1:
        a,b=enclosure(1/y,n)
        return -b,-a
    v=(y-1)/(y+1)
    if not 0<=v<1:raise ValueError(y)
    s=sum(2*v**(2*j+1)/(2*j+1) for j in range(n))
    return s,s+2*v**(2*n+1)/((2*n+1)*(1-v*v))
def rate(x,t,theta=F(1),n=24):
    assert isinstance(t,F) and isinstance(x,F) and isinstance(theta,F)
    assert 1<x and 0<t<1 and 0<theta<=1
    a,b=enclosure(x*x/theta,n)
    c,d=enclosure(1/t,n)
    return a/d,b/c
def print_bounds(bounds,digits=15):
    z=10**digits
    left,right=bounds
    print(left*z//1,-((-right*z)//1),'over',z)
if __name__=='__main__':
    x=F(1103671,10**6)
    t=F(485346419,10**9)
    certified=F(92929087807,2**54)
    assert certified>F(1,2**42)
    print_bounds(rate(x,t))
    print_bounds(rate(x,t,1-certified))
    assert rate(x,t)[0]>F(27290894,10**8)
    assert rate(x,t,1-certified)[0]>F(272916,10**6)
    print('PASS baseline arithmetic with separately checked slack bound')
