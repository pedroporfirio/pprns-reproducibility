"""Independent editorial spot-checks of PPRNS statements for TCS v6.34.
Not a formal proof and not a repetition of the original authors' complete test suite.
"""
from __future__ import annotations
from bisect import bisect_right
from fractions import Fraction
from math import lcm, prod
import json, random, sys, platform
from pathlib import Path


def first_primes(n):
    out=[]
    x=2
    while len(out)<n:
        if all(x%p for p in out if p*p<=x):out.append(x)
        x+=1
    return out

ps=first_primes(130)
L=[1]; B=[None,0]
for p in ps:
    L.append(L[-1]*p)
    B.append(B[-1]+L[-1])
# B[1] =0, B[2]=2, B[3]=8, ...
assert B[1:6]==[0,2,8,38,248]


def level(x):
    assert x>=0
    return bisect_right(B[1:],x)


def residual(x,k):return tuple(x%p for p in ps[:k])

def decode(rs,k):
    M=L[k]
    coef=[(M//p)*pow(M//p,-1,p) for p in ps[:k]]
    c=sum(r*t for r,t in zip(rs,coef))%M
    return B[k]+((c-B[k])%M)

def offset_crt_alpha(x,k):
    d=x-B[k];M=L[k]
    alpha=[((d%p)*pow(M//p,-1,p))%p for p in ps[:k]]
    C=sum(a*(M//p) for a,p in zip(alpha,ps[:k]))
    return alpha,C,(C-d)//M

checks={}
def check(key,n=1): checks[key]=checks.get(key,0)+n
rng=random.Random(63420261120)
for x in range(12000):
    k=level(x)
    assert B[k]<=x<B[k+1] and decode(residual(x,k),k)==x
    check('canonical_decode')

for a in range(248):
    for b in range(248):
        k=max(level(a),level(b));m=level(a+b)
        assert m in (k,k+1)
        if a>=b and level(a)>=level(b)+2:
            dA=a-B[level(a)];dC=b-B[level(b)]
            assert level(a-b) in (level(a)-1,level(a))
            assert (level(a-b)==level(a)) == (dA-dC>=B[level(b)])
            check('subtraction_hierarchy')
        check('addition_level_windows')

for k in range(2,7):
    for _ in range(500):
        x=B[k]+rng.randrange(L[k]); y=B[k]+rng.randrange(L[k]);
        # same-level promotion threshold
        assert (level(x+y)==k+1)==((x-B[k])+(y-B[k])+B[k]>=L[k])
        check('same_level_carry')

for k in range(2,5):
    M=L[k]
    total=0
    for u in range(M):
        for v in range(M):
            z=abs(u-v)
            count=1+sum(int(z<B[j]) for j in range(3,k+1))
            total+=count
            check('sub_locator_exhaustive')
    calculated=Fraction(total,M*M)
    expected=Fraction(1,1)+sum(
        Fraction((2*B[j]-1)*M-B[j]*(B[j]-1),M*M)
        for j in range(3,k+1))
    assert calculated==expected, (k,calculated,expected)
    check('sub_locator_expectation_exact')

for a in range(2,101):
    for b in range(2,101):
        lo=level(B[a]*B[b]); hi=level((B[a+1]-1)*(B[b+1]-1))
        assert 0<=hi-lo<=2,(a,b,lo,hi)
        check('multiplication_level_window')

for k in range(2,18):
    for _ in range(200):
        d=rng.randrange(L[k]);x=B[k]+d
        alpha,C,rho=offset_crt_alpha(x,k)
        assert C==d+rho*L[k] and 0<=rho<k
        assert (C//L[k-1])%ps[k-1]==d//L[k-1]
        # fixed-precision exact rank fallback
        Q=1<<(k*L[k]).bit_length() # guaranteed Q>k*M by potential exact power-of-two equality
        if Q<=k*L[k]:Q*=2
        Af=sum((Q*a)//p for a,p in zip(alpha,ps[:k]))
        assert Af//Q==rho
        check('crt_rank_top_digit_and_fallback')

# Checks of stable lower-coordinate words across nested subblocks.
for k in range(2,13):
    for j in range(1,min(k,5)):
        for h in {0,1,L[k]//L[j]-1}:
            if h<0 or h>=L[k]//L[j]:continue
            for t in [0,1,L[j]//2,L[j]-1]:
                assert residual(B[k]+h*L[j]+t,j)==residual(B[j]+t,j)
                check('nested_subblock_prefix')

res={'status':'PASS','checks':checks,'total_asserted':sum(checks.values()),
     'source':'Independent spot-check; exact arbitrary-precision integer oracles',
     'seed':63420261120,'python':sys.version.split()[0],
     'platform':platform.platform(),
     'scope_note':'Spot-checks only. This is not a formal or exhaustive proof of every theorem.'}
Path(__file__).with_name('review_audit_results.json').write_text(json.dumps(res,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(res,indent=2))
