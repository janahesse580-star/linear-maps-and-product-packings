"""Two exact tests on an anisotropic deformation of an even-sum lattice.
Integer velocities are expressed in dual coordinates, so the mixed normal
rows become signed coordinate pairs and other normals change by row factors.
"""
from itertools import combinations, product
from fractions import Fraction as F


if not __debug__:
    raise RuntimeError('Run without -O to retain the checks.')


def roots(d,m):
    for i,j in combinations(range(d+m),2):
        for r in ([-1] if i>=d else [-1,1]):
            yield i,j,r


def rank(rows,n):
    """Rational row reduction without division."""
    pivots={}
    for i,j,u in rows:
        v=[0]*n
        v[i],v[j]=1,u
        for col in range(n):
            a=v[col]
            if not a:
                continue
            if col not in pivots:
                pivots[col]=v
                break
            w=pivots[col]
            v=[b*w[col]-a*c for b,c in zip(v,w)]
    return len(pivots)


def characters(d,m,mod):
    S=list(roots(d,m))
    n=d+m
    count=0
    for h in product(range(mod),repeat=n):
        active=[(i,j,r) for i,j,r in S if (h[i]+r*h[j])%mod]
        if not active:
            assert len(set(h))==1 and (2*h[0])%mod==0
            continue
        assert rank(active,n)==n
        count+=1
    print('phase denominator',mod,'full rank lifts',count)


def shells(d,m):
    # q=4 gives b^2=sqrt(3)/2. Compare D^4=A+B sqrt(3) to 1 exactly.
    sol=set()
    for a in product(range(-1,2),repeat=d):
        for z in product(range(-1,2),repeat=m):
            if (sum(a)+sum(z))%2 or not(any(a) or any(z)):
                continue
            X=F(sum(i*i for i in a),2)
            Y=F(sum(i*i for i in z)-sum(z)**2,2)
            H=F(sum(z)**2,2)
            A=X*X+Y*Y+3*H*H-1
            B=2*Y*H
            if B<0:
                assert A>0 and A*A>3*B*B
            elif B>0:
                assert A>=0 or 3*B*B>A*A
            else:
                assert A>=0
                if A==0:
                    sol.add(a+z)
    exp=set()
    for i,j,r in roots(d,m):
        for sign in [-1,1]:
            v=[0]*(d+m)
            v[i],v[j]=sign,sign*r
            exp.add(tuple(v))
    assert sol==exp
    print('q=4 signed shortest labels',len(sol))


if __name__=='__main__':
    shells(4,3)
    for h in [2,3,4]:
        characters(4,3,h)
    print('PASS')
