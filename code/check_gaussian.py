"""Rational stress tests of the Gaussian comparison, including rank one.
Every test here has optimizer t=1. This does not prove a uniform bound.
"""
from fractions import Fraction as F
from math import prod, factorial

if not __debug__:
    raise RuntimeError("Run without optimization")


def moment(lam,h):
    # Coefficients of product (1-lambda_i*x)^(-1/2) from its log derivative.
    traces=[sum(v**j for v in lam) for j in range(1,h+1)]
    coeff=[F(1)]
    for j in range(1,h+1):
        coeff.append(sum(c*t for c,t in zip(coeff[::-1],traces))/(2*j))
    return 2**h*factorial(h)*coeff[h]


def bounds(weights,h):
    # Parameterization via the tilted weights fixes the minimizing parameter.
    y=[F(2*h*w,sum(weights)) for w in weights]
    lam=[u/(1+u) for u in y]
    assert 0<max(lam)<1 and sum(v/(1-v) for v in lam)==2*h
    value=moment(lam,h)
    if len(lam)==1:
        assert value==lam[0]**h*prod(range(1,2*h,2))
    # Enclose the squared ratio by Taylor bounds for exp(1).
    a=sum(F(1,factorial(i)) for i in range(37))
    b=a+F(2,factorial(37))
    factor=value**2*prod(1-v for v in lam)/(2*h)**(2*h)
    lo,hi=factor*a**(2*h),factor*b**(2*h)
    assert 0<lo<hi<1
    assert h*lo>F(1,5)
    if len(lam)==1:
        assert h*hi<1
    return 1


if __name__=='__main__':
    tests=[[1],[1,0,0],[1,1,1],[1,2,3,4],[10**8,1,0,7],[1]*96]
    cases=sum(bounds(w,h) for h in (1,2,3,4,8,16,32,64) for w in tests)
    print("Rational saddlepoint checks at prescribed t=1:",cases)
    print("For these examples the squared ratio lies between 1/(5h) and 1.")
    print("The rank-one examples also have squared ratio below 1/h.")
