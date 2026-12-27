"""Check the two-block angular estimate and the order of averaging."""
from fractions import Fraction as F
from itertools import combinations
from random import Random
import mpmath as mp

if not __debug__:
    raise SystemExit("Enable assertions")

H = 2**16
R0 = 2**28
B = F(1,64*H**2)
kappa = F(1,2**43)
assert B/4-F(8,R0**2) > B/8 > kappa
assert F(4,R0**2) < B/2
assert F(9**2*42*3,H) < F(1,4)
assert F(9**2*8,R0) < F(1,4)
assert 1+4*14**2 < 42**2
assert F(1,H**2)-B > kappa
print("rational spectral margins confirmed")

mp.mp.dps = 115
rng = Random(61742)
err = mp.mpf(0)
min_gap = mp.inf
for n0 in [2**45,2**60+27]:
    n = mp.mpf(n0)
    m = mp.ceil(6*n/H**2)
    for R in [mp.mpf(R0), mp.mpf(2)**46]:
        eps = R**(-4)
        for _ in range(25):
            angle = mp.pi*rng.randrange(1000)/500
            radius = mp.mpf(rng.randrange(1,9999))/10000
            u, v = map(lambda x: radius*x/H,[mp.cos(angle),mp.sin(angle)])
            x, y = 1+u+v/R**2, 1+u-v/R**2
            d = (R**4*(x+y)/2-1)/(R**2*mp.sqrt((R**4-1)*x*y))
            q = eps*(1-u**2/(1-eps)-v**2)/(x*y)
            err = max(err,abs((1-d*d)/q-1))
            # Exact formula for the elementary cap lower bound on the log scale.
            ct = mp.loggamma(n/2)-mp.loggamma((n-1)/2)-mp.log(mp.pi)/2
            log_prob = ct-mp.log(n-1)+(n-1)/2*mp.log(1-d*d)
            log_V = n*mp.log(2*mp.pi)-mp.loggamma(1+n)
            log_pdf = n*mp.log(n/(2*mp.pi*R**2))-n*(x+y)/2
            low = (2*mp.log(R)-mp.log(2)+mp.log(1-radius**2)
                   +2*m*mp.log(mp.sinc(H*u)*mp.sinc(H*v)))
            min_gap = min(min_gap,log_prob-log_V-log_pdf-low)
assert err < mp.mpf("1e-53") and min_gap > mp.mpf("0.6")
print("100 log-scale cap comparisons, minimum margin", mp.nstr(min_gap,10))

# The convexity bound is directional. One random clique on half the sites
# leaves all other sites isolated regardless of which half is chosen.
for n in range(2,7):
    sets = list(combinations(range(2*n), n))
    degrees = [(n-1)*int(0 in s) for s in sets]
    before = 1/(1+F(sum(degrees),len(sets)))
    after = sum(F(1,1+d) for d in degrees)/len(sets)
    assert before == F(2,n+1) and after == F(n+1,2*n) and before < after
print("PASS")
