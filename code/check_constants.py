"""Interval certificates for the product, pressure and volume estimates. Python stdlib only. No floating-point input in certificates."""
from fractions import Fraction as F
from math import factorial
from itertools import product
if not __debug__:
    raise RuntimeError("Enable assertions")


def atan(x):
    a=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(34))
    return a,a+x**69/69
def exp(x):
    assert F(0)<=x<=2
    s=sum(x**i/factorial(i) for i in range(38))
    return s,s+x**38*F(39,37)/factorial(38)
scale=10**22
def rd(x): return F((scale*x)//1,scale)
def ru(x): return -rd(-x)
def log(x):
    if x>=5:
        a,b=log(x/2)
        c,d=log(F(2))
        return a+c,b+d
    assert F(1,4)<x<5
    y=(x-1)/(x+1)
    a=2*sum(y**(2*i+1)/(2*i+1) for i in range(72))
    b=2*abs(y)**145/(145*(1-y*y))
    return rd(a-b),ru(a+b)
def fixed(x):
    sgn='-' if x<0 else ''
    assert (abs(x)*scale).denominator==1
    n=int(abs(x)*scale)
    return f'{sgn}{n//scale}.{n%scale:022}'
def show(name,a,b):
    assert a<=b
    print(name,fixed(rd(a)),fixed(ru(b)))
piL=rd(16*atan(F(1,5))[0]-4*atan(F(1,239))[1])
piU=ru(16*atan(F(1,5))[1]-4*atan(F(1,239))[0])
jL,jU=rd(2*exp(F(1))[0]/piU),ru(2*exp(F(1))[1]/piL)
cL,cU=rd(log(jL)[0]/2),ru(log(jU)[1]/2)
JL,JU=rd(jL*jL),ru(jU*jU)
show('j',jL,jU);show('c',cL,cU);show('J',JL,JU)
assert 1<4*cL and JU<F('2.995') and jU<F('1.731')<F(7,4)
assert 2*cU-log(F(3))[0]/2 < -F(88,100000)
assert 2*F('0.278238668')+log(F(61,186))[1]/2 < -F('0.0004')
show('fixed tilt loss',log(F(5,2))[0]/4,log(F(5,2))[1]/4)
show('fixed tilt gain',log(F(6,5))[0]/4,log(F(6,5))[1]/4)
show('thin aspect ratio',jU/(jU-1),jL/(jL-1))
show('P*',2*cL/log(JU/2)[1],2*cU/log(JL/2)[0])
pL,pU=F('1.38834736356644'),F('1.38834736356645')
assert pL*(2*exp(cU/pL)[1]-1)<JL-1<JU-1<pU*(2*exp(cL/pU)[0]-1)
show('p0',pL,pU)
for P,upper in [(4,F('0.184209136')),(8,F('0.207479547')),(0,F('0.228939083'))]:
    hl=rd(exp(2*cL/P)[0]) if P else F(1)
    hu=ru(exp(2*cU/P)[1]) if P else F(1)
    al=rd((2-1/hl)**2/(4*(1-1/JU)))
    au=ru((2-1/hu)**2/(4*(1-1/JL)))
    ll=log(4*(1-au))[0]/4
    lu=log(4*(1-al))[1]/4
    assert lu<upper
    show(f'P={P or "inf"} A',al,au)
    show('loss',ll,lu)
qL=2/piU;qU=2/piL
show('I(2/pi)',(qL-1-log(qU)[1])/2,(qU-1-log(qL)[0])/2)
assert (qL-1-log(qU)[1])/2>F('0.04410123882')
def d2(j):return 1-1/(4*(1-1/j**2))
assert d2(F(7,4))>(F(7,4))**3/9 and d2(jL)>F('0.6246') and jU**3/9<F('0.576')
# Rational identities at many parameters. Proof uses exact polynomial expansions.
count=0
for q,k in product(range(142,176),range(0,51)):
    j=F(q,100);J=j*j;D=d2(j);s=F(k,50)
    assert j/(j+1)-D==(j-2)**2/(4*(j*j-1))
    assert D-s+s*s/4-J*(1-s)**2/4==-(J-1)/4*(s-(J-2)/(J-1))**2
    assert -9*J**2+23*J-12<0 and D>j**3/9
    count+=1
print(count,'identity checks')
# The KL expression is increasing in k. Upper-bound k rationally.
k=F('0.077350269190')
assert 3*(2*k+1)**2>4
def log_small(a):
    if a>=F(1,4)+F(1,100):
        return log(a)
    L,U=log_small(2*a)
    l,u=log(F(2))
    return L-u,U-l
B=(1+k)*log(1+k)[1]-k*log_small(k)[0]
print('spherical bound below',fixed(ru(B)))
assert B<F('0.278238668')
assert 2*F('0.278238668')+log(F(61,186))[1]/2 < -F('0.0009')
print('PASS')
