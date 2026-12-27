"""Exact checks on the competition between the balanced and axial directions.
No floating-point comparisons are used. The asymptotic reasoning is in the paper.
"""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run without optimization")


def polynomial(b):
    return 4*(1-b)**9*(1+b)**3-1


def lower(b):
    return 4*(1-b*(1+b)/2)**6


def test_at(y):
    return (y**6+1)**10 / (1024*y**15*(y**5-1)**6)


def main():
    left, right = F(1,6), F(1,5)
    assert polynomial(left)>0>polynomial(right)
    print("Balanced-direction root lies strictly between 1/6 and 1/5.")
    assert test_at(F(7,5)) < F(91,50) < F(37,20) < lower(right)
    print("exp(24 times the quadratic-test exponent) < 91/50")
    print("exp(24 times the minimax exponent) > 37/20")
    for _ in range(110):
        b = (left+right)/2
        if polynomial(b)>0:
            left = b
        else:
            right = b
    assert polynomial(left)>0>=polynomial(right)
    assert F(19,100)<left<right<F(192,1000)
    assert right-left<F(1,10**34)
    assert F(193,100)<lower(right)<lower(left)<F(194,100)
    print("110 bisections with rational endpoints passed.")
    print("1.93 < exp(24 times the minimax exponent) < 1.94")


if __name__ == "__main__":
    main()
