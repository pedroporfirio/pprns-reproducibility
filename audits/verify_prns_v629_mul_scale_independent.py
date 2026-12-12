#!/usr/bin/env python3
"""Independent exact arithmetic audit for PRNS/PPRNS v6.29.

Checks the UNIVERSAL two-boundary multiplication theorem with big integers,
CRT-rank and rational-lattice scale decisions. Does not establish speedups.
"""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction as Q
from random import Random
import json
from pathlib import Path

OUT = Path(__file__).with_name('v629_independent_math_checks.json')
RNG = Random(62920261118)
LIMIT_K=1600

def primes_below(n):
    sieve = bytearray(b'\x01')*(n+1)
    sieve[:2]=b'\x00\x00'
    for p in range(2, int(n**.5)+1):
        if sieve[p]: sieve[p*p:n+1:p]=b'\x00'*(((n-p*p)//p)+1)
    return [i for i,c in enumerate(sieve) if c]

P=primes_below(50000)
assert len(P)>3500
L=[1]
B=[None,0]
for p in P:
    L.append(L[-1]*p)
    B.append(B[-1]+L[-1])

metrics=Counter()
Ufreq=Counter()
examples=[]

# Verify exact number of *crossed boundaries* and the inequality used in proof.
for k in range(1,LIMIT_K+1):
    a=B[k]*B[k]
    b=(B[k+1]-1)**2
    start=bisect_right(B,a,lo=1)
    end=bisect_right(B,b,lo=1)
    u=end-start
    Ufreq[u]+=1
    assert u<=2,(k,u)
    # lower, upper levels are exact by the partition
    assert u==(end-1)-(start-1)
    if k>=3:
        assert a>=B[k+1]
        if start<len(B)-2:
            m=start
            assert m>=k+2
            assert B[m+2]*a>B[m]*b, (k,m)
            assert (P[k-1]+2)*(P[k-1]+6)>(P[k-1]+1)**2
    metrics['uniform_product_levels_checked']+=1
    if k<=12 or k in (20,50,100,250,500,1000,1600):
        examples.append({'k':k,'candidate_level_range':[start-1,end-1], 'U':u})

# Inspect exact grid cells. A cell is ambiguous iff its min and max integer
# products straddle a progressive threshold. Each cell has W^2 input pairs.
for k in range(2,11):
    lo=B[k]**2; hi=(B[k+1]-1)**2
    boundaries=B[bisect_right(B,lo,lo=1):bisect_right(B,hi,lo=1)]
    for t in range(1,min(k,3)):
        W=L[k-t];N=L[k]//W
        counts={boundary:0 for boundary in boundaries}
        # Bounded size: k<=10 and t<=2 implies N <= p_k*p_(k-1).
        for ii in range(N):
            xlo=B[k]+ii*W; xhi=xlo+W-1
            for jj in range(N):
                ylo=B[k]+jj*W; yhi=ylo+W-1
                mn=xlo*ylo;mx=xhi*yhi
                for v in boundaries:
                    if mn<v<=mx:
                        counts[v]+=1
        assert all(c<=4*N for c in counts.values()),(k,t,N,counts)
        assert sum(counts.values()) <=8*N
        metrics['ambiguous_grid_cases_checked']+=1

# Exact arithmetical version of rank-with-future-shadow and dyadic enclosures.
def rank_and_offset(k, x):
    M=L[k]; d=x-B[k]
    c=[]
    for i in range(k):
        p=P[i]
        Mi=M//p
        u=pow(Mi,-1,p)
        c.append((((x-B[k])%p)*u)%p)
    r=P[k]  # next prime shadow of this very x
    sr=x%r
    dr=(sr-B[k])%r
    rho=((sum(ci*((M//p)%r) for ci,p in zip(c,P[:k]))-dr)*pow(M,-1,r))%r
    assert 0<=rho<k
    assert sum(ci*(M//p) for ci,p in zip(c,P[:k]))-rho*M==d
    return rho, c


def theta_interval(k, rho, coeff, F):
    n=1<<F
    s=sum((n*ci)//P[i] for i,ci in enumerate(coeff))
    return (Q(s,n)-rho,Q(s+k,n)-rho)


def isum(x,y):return(x[0]+y[0],x[1]+y[1])
def idiff(x,y):return(x[0]-y[1],x[1]-y[0])
def iscale(x,a):
    lo,hi=x
    return (min(lo*a,hi*a),max(lo*a,hi*a))
def iprod(x,y):
    z=[a*b for a in x for b in y]
    return (min(z),max(z))


def certified_decision(kind,k,x,ell=None,y=None,threshold=None):
    rho,c=rank_and_offset(k,x)
    if ell is not None: rho2,c2=rank_and_offset(ell,y)
    if kind=='cmp':
        E=Q(x-y,L[k]);T=Q(0);H=L[k]
    elif kind=='add':
        E=Q(x-B[k],L[k])+Q(y-B[ell],L[k]);T=Q(L[k]-B[ell],L[k]);H=L[k]
    elif kind=='sub':
        E=Q((x-B[k])-(y-B[ell]),L[k]);T=Q(B[ell],L[k]);H=L[k]
    elif kind=='div':
        E=Q(x-B[k],L[k]);T=Q(B[k],L[k]);H=L[k]
    elif kind=='mul':
        E=Q(x*y,L[k]*L[ell]);T=Q(threshold,L[k]*L[ell]);H=L[k]*L[ell]
    else: raise ValueError(kind)
    assert E*H==int(E*H)
    expected=E>=T
    for F in (4,8,16,32,64,128,256,512):
        a=theta_interval(k,rho,c,F)
        if kind=='cmp':b=theta_interval(ell,rho2,c2,F); interval=idiff(a,b)
        elif kind=='add':b=theta_interval(ell,rho2,c2,F);interval=isum(a,iscale(b,Q(L[ell],L[k])))
        elif kind=='sub':b=theta_interval(ell,rho2,c2,F);interval=idiff(a,iscale(b,Q(L[ell],L[k])))
        elif kind=='div':interval=a
        elif kind=='mul':
            b=theta_interval(ell,rho2,c2,F)
            interval=iprod(isum(a,(Q(B[k],L[k]),)*2),isum(b,(Q(B[ell],L[ell]),)*2))
        lo,hi=interval
        assert lo<=E<=hi,(kind,lo,E,hi)
        if lo>=T:got=True;route='interval';break
        if hi<T:got=False;route='interval';break
        if H*(hi-lo)<1:
            n=(H*lo).__ceil__()
            assert E==Q(n,H),('lattice',kind,lo,E,hi,n)
            got=Q(n,H)>=T;route='lattice';break
    else:raise AssertionError(('precision did not terminate',kind,k,ell))
    assert got==expected,(kind,k,x,ell,y,T,E,route)
    metrics['scale_'+kind]+=1
    metrics['scale_route_'+route]+=1
    metrics['scale_precision_Fmax']=max(metrics['scale_precision_Fmax'],F)
    if E==T:metrics['scale_equality_cases']+=1

for k in range(1,13):
    for _ in range(70):
        x=B[k]+RNG.randrange(L[k])
        ell=RNG.randint(1,k)
        y=B[ell]+RNG.randrange(L[ell])
        if ell==k: certified_decision('cmp',k,x,ell,y)
        certified_decision('add',k,x,ell,y)
        if k>=ell+2: certified_decision('sub',k,x,ell,y)
        if k>=2: certified_decision('div',k,x)
        low=x*y
        # verify actual progressive boundaries and general equality in same lattice
        j=bisect_right(B,low,lo=1)-1
        candidates=[j,min(j+1,len(B)-2)]
        for cj in candidates:
            certified_decision('mul',k,x,ell,y,threshold=B[cj])
        if _%13==0:
            certified_decision('mul',k,x,ell,y,threshold=low)
    # Engineered equality for ADD, comparison, DIV2, and long-gap SUB
    certified_decision('cmp',k,B[k],k,B[k])
    if k>=2:
        certified_decision('add',k,B[k],k,L[k])
        certified_decision('div',k,2*B[k])
    if k>=4:
        ell=k-2
        certified_decision('sub',k,B[k]+B[ell],ell,B[ell])

result={'status':'PASS','multiplication_U_counts':dict(sorted(Ufreq.items())),
        'multiplication_samples':examples,'metrics':dict(metrics),
        'details':'Exact integer computation; evaluation of ScaleGE uses rational intervals, no floating-point; timings not measured.'}
OUT.write_text(json.dumps(result,indent=2,ensure_ascii=False))
print(json.dumps(result,indent=2,ensure_ascii=False))
