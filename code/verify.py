"""Rational enclosures for numerical constants, plus independent finite tests."""
from fractions import Fraction as Q
from math import factorial, prod, sqrt
from random import Random

if not __debug__:
    raise SystemExit("Enable assertions.")


def exp_lo(x):
    assert isinstance(x,Q) and 0 <= x <= 2
    return sum(x**j/factorial(j) for j in range(25))


def exp_hi(x):
    return exp_lo(x)+Q(13,12)*x**25/factorial(25)


def atan_inv(n):
    s = sum(Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(16))
    return s,s+Q(1,33*n**33)


a, b = atan_inv(5)
c, d = atan_inv(239)
lo, hi = Q("1.730511958864"), Q("1.730511958865")
assert lo*(16*b-4*c) < 2*exp_lo(Q(1))
assert hi*(16*a-4*d) > 2*exp_hi(Q(1))
assert exp_hi(Q(".5484172947")) < lo < hi < exp_lo(Q(".5484172948"))
assert exp_hi(Q(".0008")) * hi**2 < 3
assert exp_hi(4*Q(".278238668")+Q(".0008"))*61 < 186
assert hi < Q(7,4) and hi**2 < Q("2.995")
assert Q("1.389")*(2*exp_lo(Q(".2742086473")/Q("1.389"))-1) > hi**2-1
print("strict cap margins and soft parameter threshold confirmed")


def determinant(j):
    return 1-j*j/(4*(j*j-1))


assert determinant(Q(7,4)) > Q(7,4)**3/9
for P, max_loss in [(4,".184209136"),(8,".207479547"),(0,".228939083")]:
    # X is a lower bound for H. Decrease A to upper bound the loss.
    X = exp_lo(Q(".5484172947")/P if P else Q(0))
    A = (2-1/X)**2/(4*(1-hi**(-2)))
    assert 4*(1-A) < exp_lo(4*Q(max_loss))
    print("P", P or "infinity", "loss below", max_loss)


# Independent test of the envelope by substitutions before optimizing over x.
rng = Random(12473)
for _ in range(20000):
    lam = rng.random()
    u = float(lo)**(-1-lam)
    A = u if u >= .5 else 1/(4*(1-u))
    w, q = 1/(1+lam), lam/(1+lam)
    t = 1+4*rng.random()
    x, y = 1+5*rng.random(), 1+3*rng.random()
    def objective(x,y):
        return y**(lam-1)*max(0,x*y-max(0,x+y-t)**2/(4*A))
    if t <= 2*(1-A):
        bound = 1-(2-t)**2/(4*A)
    elif t <= (1-A)/q:
        bound = t-1+A
    else:
        bound = w*(q/(1-A))**lam*t**(1+lam)
    z = max(1,q*t/(1-A))
    assert objective(x,y) <= bound+1e-11
    assert abs(objective(max(1,t+(2*A-1)*z),z)-bound) < 1e-11
    assert bound <= u*t**(2*(1+lam))+1e-11
print("20000 samples of the radial envelope")


def det(M):
    A = [list(map(Q,row)) for row in M]
    for j in range(len(M)):
        assert A[j][j] > 0
        for k in range(j+1,len(M)):
            r = A[k][j]/A[j][j]
            for i in range(j,len(M)):
                A[k][i] -= r*A[j][i]
    return prod(A[i][i] for i in range(len(M)))


# Check log-submodularity and Schur complement bounds using anisotropic
# block matrices, with determinant powers enclosed by rational bisection.
def lower(a,n):
    r,s = Q(0), max(Q(1),a)
    for _ in range(150):
        y = (r+s)/2
        if y**n <= a:
            r = y
        else:
            s = y
    assert s-r < Q(1,10**15)
    return r


for m in range(120):
    n = 2+m%3
    indices = range(2*n)
    M = [[Q(rng.randint(-50,50),7) for _ in indices] for _ in indices]
    F = [[sum(M[i][k]*M[j][k] for k in indices)+Q(i==j,41) for j in indices]
         for i in indices]
    t, u = Q(1+m%7,15), Q(1+m%11,19)
    def bump(a,b):
        return [[F[i][j]+(a if i<n else b)*(i==j) for j in indices]
                for i in indices]
    H = bump(t,u)
    assert det(F)*det(H) <= det(bump(t,0))*det(bump(0,u))
    B = [row[:n] for row in F[:n]]
    C = [row[n:] for row in H[n:]]
    left = lower(det(F),n)+t*lower(det(C),n)+u*lower(det(B),n)
    assert left**n <= det(H)
print("120 exact determinant comparisons")
print("PASS")
