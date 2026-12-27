"""Independent integration for shear row counts and exact basis checks.
Endpoints on the variance lines are floating-point estimates from
the partial sum and a mathematical tail bound. They exclude rounding error."""
import itertools
from fractions import Fraction as Q
from math import gcd, pi, sqrt, prod
from collections import defaultdict
if not __debug__:
    raise RuntimeError("Enable assertions")
# d=1,m=3,N=4; horizontal/vertical period 1, K=1. Non-symmetric marked example.
P=3
S=((0,0,0,0),(1,0,0,0),(0,1,0,0),(2,2,0,0),(1,1,1,0),(2,0,1,2))
Z=len(S)*pi*pi/2
def limit(i,H=550):
    base={tuple((x-y)%P for x,y in zip(z,S[i])) for z in S}
    counts={(a,b):sum(tuple(a*x%P for x in u) in base and tuple(b*x%P for x in u) in base
        for u in itertools.product(range(P),repeat=4)) for a in range(P) for b in range(P) if a+b}
    accum=0.
    for h in range(1,H+1):
        for a in range(1,h+1):
            if gcd(a,h)!=1:continue
            for b in (-1,1):
                accum+=counts[a%P,b*h%P]/h**4
                if a<h:accum+=counts[h%P,(a*b)%P]/h**4
    return (Z*accum/len(S),2*Z/H**2)
def integrate(i,R):
    # Direct variance: each primitive ray is driven by one uniform circle variable.
    # Distinct primitive lines are pairwise independent. Integrate step functions.
    rays=defaultdict(list)
    for z in S:
        x,*y=[(u-v)%P for u,v in zip(z,S[i])]
        for p in itertools.product(*(range(-R*P+t,R*P,P) for t in y)):
            ell=gcd(*p)
            if not ell or sum(q*q for q in p)>=(R*P)**2:continue
            if next(a for a in p if a)<0:ell=-ell
            ray=tuple(a//ell for a in p)
            rad=sqrt(1-sum(a*a for a in p)/(R*P)**2)/(R**3*abs(ell))
            for j in range(abs(ell)):
                c=((-x/P+j)/ell)%1
                for w in (-1,0,1):
                    lo,hi=max(0.,c+w-rad),min(1.,c+w+rad)
                    if lo<hi:rays[ray].extend(((lo,1),(hi,-1)))
    mean=var=0.
    for events in rays.values():
        x=k=a=b=0
        for y,d in sorted(events):
            a+=(y-x)*k
            b+=(y-x)*k*k
            k+=d
            x=y
        assert k==0
        mean+=a
        var+=b-a*a
    return len(rays),mean,var
print('Z',Z)
for i in (0,3):
    v,e=limit(i)
    print('i',i,'approx_var_endpoints',v,v+e)
    for R in (2,4,8,14):
        nr,m,s=integrate(i,R)
        print(' R,lines,mean,var',R,nr,'%.9f %.9f'%(m,s),'relative deviation','%.5g %.5g'%(m/Z-1,s/v-1))
    assert abs(m/Z-1)<0.002 and abs(s/v-1)<0.005
# Rational Gauss--Jordan checks independent of cofactor expansion.
def inv(A):
    k=len(A)
    M=[list(map(Q,row))+[Q(i==j) for j in range(k)] for i,row in enumerate(A)]
    det=Q(1)
    for j in range(k):
        p=next(i for i in range(j,k) if M[i][j])
        if p!=j:
            M[j],M[p]=M[p],M[j]
            det=-det
        det*=M[j][j]
        M[j]=[x/M[j][j] for x in M[j]]
        for i in range(k):
            if i!=j:M[i]=[x-M[i][j]*y for x,y in zip(M[i],M[j])]
    return det,[row[k:] for row in M]
cnt=0
for k in range(2,10):
    for t in (1,2,3,8,21,113,1007):
        r=t*t+1
        C=[[r*(q==j)-(t if j==k-1 else 1)*(q==j-1) for q in range(k)] for j in range(1,k)]
        D=[[0]*(k-2)+[1,-t]]+C
        det,I=inv(D)
        h=[r**a for a in range(k-1,0,-1)]+[t]
        assert det==1 and [row[0] for row in I]==h
        A=[x/r**(k-1) for x in I[0][1:]]
        assert [r**(k-1)*(D[0][j]+sum(A[i]*C[i][j] for i in range(k-1))) for j in range(k)]==[1]+[0]*(k-1)
        y=[Q((53*j+9)%97,97) for j in range(k)]
        u=y[-1]/t
        for j in reversed(range(k-1)):
            u+=(y[j]-h[j]*u-round(y[j]-h[j]*u))/h[j]
        assert max(abs(q*u-v-round(q*u-v)) for q,v in zip(h,y))<=Q(t,2*(r-1))
        cnt+=1
print('exact matrix and circle checks',cnt)
cnt=0
for N,bs in ((2,[3]),(3,[2,3]),(2,[2,4,3]),(4,[2,2])):
    b=prod(bs)
    grid=set()
    for ds in itertools.product(*(itertools.product(range(s),repeat=N) for s in bs)):
        grid.add(tuple(sum(d[i]*prod(bs[j+1:]) for j,d in enumerate(ds)) for i in range(N)))
    assert len(grid)==b**N and all(0<=a<b for v in grid for a in v)
    cnt+=len(grid)
print('distinct mixed-radix points',cnt)
print('PASS')
