"""Exact checks for marked slopes and for the exceptional shear."""
from fractions import Fraction as Q
from itertools import product
from math import gcd
from random import Random
if not __debug__:
    raise SystemExit("Enable assertions")


def mult(p,a,v):
    return tuple(a*x%p for x in v)


def check(p,points):
    grid = list(product(range(p),repeat=4))
    assert len(set(points)) == len(points)
    count = largest = 0
    orig = points[0]
    S = set(tuple((x-y)%p for x,y in zip(v,orig)) for v in points)
    for a in range(1,2*p+1):
        for b in range(-p,p+1):
            if b == 0 or gcd(a,b)>1:
                continue
            direct = sum(mult(p,a,z) in S and mult(p,b,z) in S for z in grid)
            pairs = sum(mult(p,b,x)==mult(p,a,y) for x in S for y in S)
            assert direct == pairs
            largest = max(largest,pairs)
            count += 1
    return count,largest


for modulus in (3,5,6):
    points = [(x,1,2,1) for x in range(modulus) if x in (0,2,3,4)]
    counts, high = check(modulus,points)
    if modulus == 6:
        assert high > len(points)
    else:
        assert high <= len(points)
    print("modulus",modulus,"slopes",counts,"M",len(points),"max compatibility",high)


def matmul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def det_by_first_row(a):
    if len(a)==1:
        return a[0][0]
    return sum((-1)**j*y*det_by_first_row([row[:j]+row[j+1:] for row in a[1:]])
               for j,y in enumerate(a[0]) if y)


rng = Random(8191)
total = 0
for k in range(2,11):
    I = [[int(i==j) for j in range(k)] for i in range(k)]
    for t in (2,7,10,50,101,123456):
        r = t*t+1
        h = [r**j for j in range(k-1,0,-1)]+[t]
        C = [[r*(i==j)-(t if i==k-1 else 1)*(j==i-1)
              for j in range(k)] for i in range(1,k)]
        D = [[0]*(k-2)+[1,-t]]+C
        assert det_by_first_row(D)==1 and matmul(D,[[v] for v in h])==[[row[0]] for row in I]
        A = [Q(-1,r**j) for j in range(k-1,1,-1)]+[Q(t,r)]
        # Check the whole reduced basis including the integer shear.
        J = rng.choices(range(-20,21),k=k-1)
        S = [[1]+[-x for x in J]]+I[1:]
        L = [[r**(k-1)*x for x in [1]+[a+j for a,j in zip(A,J)]]]
        L += [[Q(x,r) for x in row] for row in I[1:]]
        assert matmul(L,matmul(S,D)) == [I[0]]+[[Q(x,r) for x in row] for row in C]
        for _ in range(20):
            p = [Q(rng.randrange(3001),3001) for j in range(k)]
            u = p[-1]/t
            for i in range(k-2,-1,-1):
                q = p[i]-h[i]*u
                u += (q-round(q))/h[i]
            assert all(abs(v*u-x-round(v*u-x))<=Q(t,2*(r-1)) for v,x in zip(h,p))
            total += 1
print("mixed basis and exact circle checks",total)
print("PASS")
