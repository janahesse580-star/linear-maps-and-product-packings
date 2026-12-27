"""Check direct determinant derivative and limiting mode coefficient separately."""
import mpmath as m
if not __debug__:
    raise RuntimeError('Run without -O to retain the checks.')

m.mp.dps=80
M=m.mpf
log=m.log
def loc(t,d):
    h=m.sqrt((1-m.power(2,-1/t))**t-M(d-1)/(2*d))
    return (1-t)*log(2)/2+(d*log(m.pi)-m.loggamma(1+d)-log(2*m.sqrt(d)*h)+(d-M('.5'))*log(2))/(2*d)
def pred(t,d):
    v=1-2**(-1/t)
    u=1-v
    b=v**(t/2)
    m_zz=b**(2/t-2)*(b**2-M(d-1)/(2*d))
    return log(2)+(u*log(u)+v*log(v))/(2*d*m_zz)
e=0
for d in [8,15,31,64,127,256,511,10001,10**8]:
    for i in range(1,20):
        t=M(i)/20
        e=max(e,abs(-2*m.diff(lambda a: loc(a,d),t)-pred(t,d)))
assert e<M('1e-68')
print('mpmath',m.__version__,'digits',m.mp.dps,'171 determinant checks, errors below 1e-68')
for d in [32,1024,32768,1048576]:
    a=M('.25'); b=M('.75')
    print(d,m.nstr(loc(a,d),13),m.nstr(loc(b,d),13),m.nstr(loc(a,d)-loc(b,d),13))
print('limit of interval drop',m.nstr(log(2)/4,13))
print('PASS')
