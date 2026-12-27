"""Symbolic identities and high-precision tests of energy variations.
These finite checks are separate from the proofs of uniform estimates.
"""
import itertools
import sympy as S
import mpmath as mp

if not __debug__:
    raise RuntimeError('Run without -O to retain the checks.')


def rectangular():
    w,x,X,Y=S.symbols('w x X Y',positive=True)
    e=1-w
    y=(1-w*x)/e
    # X=x^t and Y=y^t can be left as independent formal variables.
    f,g=x*Y/X,y*X/Y
    H2=w*w*x*f+e*e*y*g+2*w*e*x*y
    Q=w*w*f+e*e*g+w*e*(x+y)
    L=w*e*(x-y)*(X-Y)*(w*x/X+e*y/Y)
    assert S.cancel(Q-H2-L)==0
    assert S.cancel(w*f+e*g-H2-w*e*x*y/(X*Y)*(X-Y)**2)==0
    print('Two rectangular identities exact')


def integral():
    mp.mp.dps=60
    worst=0
    for s,w,t,b in [(2,mp.mpf('0.5'),1,1),(50,mp.mpf('0.2'),2,-4),
                     (101,mp.mpf('0.125'),mp.mpf('0.4'),5)]:
        x0=1+s*w*t/2
        left=mp.loggamma(x0+1j*b*t/2)-mp.loggamma(x0)-1j*b*t/2*mp.log(w)
        def integrand(x):
            return (mp.expm1(-1j*b*x)+1j*b*x)*mp.exp(-s*w*x)/(x*mp.expm1(2*x/t))
        right=1j*b*t/2*(mp.digamma(x0)-mp.log(w))+mp.quad(integrand,[0,1,mp.inf])
        worst=max(worst,abs(left-right))
    assert worst<mp.mpf('1e-46')
    print('Log-Gamma exponent integral, 3 errors below 1e-46')


def high_precision():
    mp.mp.dps=55
    D=mp.mpf
    one=D(1)
    F=mp.fsum
    log=mp.log
    def show(tag, errors):
        worst=max(map(abs,errors))
        print(tag,len(errors),'errors below 1e-25')
        assert worst < D('1e-25')
    print('mpmath',mp.__version__,'sympy',S.__version__,'digits',mp.mp.dps)
    # Average the second Taylor coefficient over every rectangular sign array
    # without using its covariance formulas to compute the differentiated energy
    errors=[]
    for d,m,p,t in [(2,3,D(4),D('.47')),(1,2,D('1.125'),one),(2,2,D('2.5'),D('.15'))]:
        N=d+m; w=D(d)/N; e=1-w; q=2/t; s=N*p
        X=mp.matrix([D(i+1)/(d+2) for i in range(d)])
        Y=mp.matrix([D(1-i*3)/(m+1) for i in range(m)])
        def length(X,Y):return (w*(mp.fdot(X,X)/w)**(1/t)+e*(mp.fdot(Y,Y)/e)**(1/t))**(t/2)
        r=length(X,Y); x=(mp.fdot(X,X)/(w*r*r))**(1/t);y=(mp.fdot(Y,Y)/(e*r*r))**(1/t)
        def twice(u):
            U=mp.matrix([u[j*m:(j+1)*m] for j in range(d)])
            def kernel(h):
                vx=X+w*h*U*Y+w*e*h*h/2*U*U.T*X
                vy=Y+e*h*U.T*X+w*e*h*h/2*U.T*U*Y
                return (length(vx,vy)/r)**(-s)
            return mp.diff(kernel,0,2)/(s*N*w*e)
        lhs=F(twice(u) for u in itertools.product([-1,1],repeat=d*m))/2**(d*m)
        H=w*x**(1-t/2)*y**(t/2)+e*y**(1-t/2)*x**(t/2)
        B=w*x**(1-t)*y**t+e*y**(1-t)*x**t
        L=w*e*(x-y)*(x**t-y**t)*(w*x**(1-t)+e*y**(1-t))
        errors.append(lhs-((p-1)*H**2-L-q/N*(B-H**2)+2*B/N))
    show('rectangular Hessians',errors)
    # The subtracted entropy integral
    errors=[]
    for r in [D('.34'),D('1'),D('8.1')]:
        for u in [D(0),D('.02'),D('4.2')]:
            # integrate v from 0 to infinity by u0=1/(1+v), use log1p
            def integrand(x):
                a=(u-1)*x
                if x<D('1e-25'):return (r+1)*(u-1)**2/2
                return (1-x)**r*(mp.expm1(-r*mp.log1p(a))+r*a)/(x*x*r)
            val=mp.quad(integrand,[0,D('.5'),D('.95'),1])
            errors.append(val-((u*log(u) if u else 0)-u+1))
    show('entropy transform',errors)


if __name__ == '__main__':
    rectangular()
    high_precision()
    integral()
    print('PASS')
