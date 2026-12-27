"""Tests for the asymmetric two-sphere comparison. Python 3.12, mpmath 1.4.1."""
import mpmath as m
if not __debug__:
    raise RuntimeError('Run without -O to retain the checks.')
m.mp.dps=57
M=m.mpf

def lv(n):
    d=M(n)/2
    return d*m.log(m.pi)-m.loggamma(1+d)


def cap(n,r,d):
    # Cap cross-sections in the distance from the separating plane.
    # Change variables z^2=d^2+(r^2-d^2)(1-exp(-2t/(n+1))).
    u=r*r-d*d
    q=lambda t: m.exp(-t)/m.sqrt(d*d+u*(-m.expm1(-2*t/(n+1))))
    return lv(n-1)+(n+1)*m.log(u)/2-m.log(n+1)+m.log(m.quad(q,[0,2,8,24,60,140]))


def compare(n,t,u,v):
    a,b=m.exp(-u/M(n)),m.exp(-v/M(n))
    x=m.sqrt(t/2)
    D=x+(a*a-b*b)/(4*x)
    left,right=cap(n,a,D),cap(n,b,2*x-D)
    g=left+m.log1p(m.exp(right-left))-2*lv(n)+u+v
    Q=1-x*x
    p=lv(n)-lv(2*n)-n*m.log(2)+n*m.log(Q)/2
    s=(t-1)/(2-t)
    return n*(g-p+m.log(1+2*s)/2+s*(u+v))


for t in [M(1)/32,M('0.7'),M(1),M('1.5'),M(63)/32]:
    u,v=M(1),M(2)
    Q=1-t/2
    c=-M('0.5')-2*Q/t+(u*u+v*v-(u-v)**2/(2*t)-u-v)/(2*Q)-(u+v)**2/(4*Q**2)
    err=[]
    for n in [2**15,2**20,2**26]:
        err.append(abs(compare(n,t,u,v)-c))
    assert err[-1]<M('0.0001')*(1+abs(c)) and err[-1]<err[0]/500
    print('t',m.nstr(t,8),'relative correction',m.nstr(c,16),'residuals',*(m.nstr(x,4) for x in err))

count=0
for H in (512,1024,4096):
    n=H**4+7
    for alpha in (M('1e-18'),M('0.07'),M('0.94'),M(1)):
        order=m.ceil(3*n*(1-alpha**2/2)/(2*H**2))
        k=n*alpha**3/(12*order*H**3)
        for j in range(-100,101):
            if j==0:
                continue
            x=M(j)/100
            z=x/H
            h=n/2*(m.log1p(alpha*z)-alpha*z)+2*order*(m.log(m.sinc(x))+m.log1p(-k*m.sin(x)**3))
            assert h < M(n-3)*m.log1p(-z*z)/2
            count+=1
print('Angular minorant samples',count)
print('PASS')
