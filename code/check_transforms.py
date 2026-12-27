"""Checks for the two-block comparison. Quadrature tests are numerical only."""
import itertools
import sympy as S

if not __debug__:
    raise RuntimeError("Run without optimization")


def tilt():
    t,z,p=S.symbols('t z p',positive=True)
    # t=tanh L, z=tanh(mL), c=cosh L.
    c=(1-t*t)**(-S.Rational(1,2))
    V=c*(1-t/z)
    R=(V*c+(p-1)*V**2)/p
    assert S.simplify((V-R*c)/V*p*(1-t*t)*z/t-((p-1)-p*t*z))==0
    assert S.simplify(V*c-(1-t/z))!=0
    print('Interior active tilt derivative sign exact')


def tableau(n,I):
    k=len(I)
    c=n-k
    J=list(I)+[2*n+1-i for i in I[::-1]]
    mu=[c-i+j+1 for j,i in enumerate(I)]
    outer=[i-j-1 for j,i in enumerate(J)][::-1]
    assert outer==[c+a for a in mu]+[c-a for a in mu[::-1]]
    cells={}
    cnt=[0]*k
    for row,x in enumerate(outer):
        for col in range(x-1,(c if row<k else 0)-1,-1):
            if row<k:
                val=row
            else:
                val=k-1-sum(col<y for y in outer[row+1:])
            assert 0<=val<k
            assert cells.get((row,col+1),k)>=val
            assert cells.get((row-1,col),-1)<val
            cells[row,col]=val
            cnt[val]+=1
            assert all(a>=b for a,b in zip(cnt,cnt[1:]))
    assert cnt==[c]*k
    return 1


def beta_moments():
    # Product coefficients after the auxiliary beta average.
    n,a=S.symbols('n a', positive=True)
    for j in range(12):
        val=S.rf(a,2*j)/(4**j*S.factorial(j)*S.rf(n/2,j))
        val*=S.rf(n/2,j)/S.rf((a+1)/2,j)
        assert S.cancel(val-S.rf(a/2,j)/S.factorial(j))==0
    print('Beta and sphere series, 12 identities exact')


def integrals():
    # Polar integration and the normalized maximum formula are independent.
    import mpmath as mp
    mp.mp.dps=58
    worst=mp.mpf(0)
    for n,s in [(1,'1.25'),(2,'1.1'),(4,'2.2'),(7,'4'),(13,'1.12')]:
        a=n*mp.mpf(s)
        k=mp.mpf(n)/2
        def weight(t):
            return mp.sin(t)**(n-1)*abs(mp.cos(t))**(a-n)
        num=mp.quad(weight,[0,mp.pi/4,mp.pi/2])
        den=mp.quad(lambda t: weight(t)*(1+mp.cos(t))**(-a),
                    [0,mp.pi/4,mp.pi/2])
        target=mp.power(2,a)*mp.beta(k,1+a-k)/mp.beta(k,1+(a-n)/2)
        worst=max(worst,abs(num/(den*target)-1))
    assert worst<mp.mpf('1e-34')
    print('Five sphere integral ratios, relative errors below 1e-34')
    for m in [1,2,3,4,5,19,64,101]:
        for x in map(mp.mpf,['0.01','0.64','0.987','1']):
            t=mp.sqrt(1-x)
            product=mp.fprod(mp.sqrt(1-x*mp.cos(mp.pi*(2*j+1)/(2*m))**2)
                             for j in range(m))
            polynomial=((1+t)/2)**m+((1-t)/2)**m
            assert abs(product/polynomial-1)<mp.mpf('1e-42')
    print('32 spectral products, relative errors below 1e-42')


if __name__=='__main__':
    tilt()
    print('LR fillings checked',sum(tableau(n,I) for n in range(1,11)
          for l in range(1,n+1) for I in itertools.combinations(range(1,n+1),l)))
    beta_moments()
    integrals()
