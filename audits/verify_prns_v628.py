"""Exact independent checks for PRNS/TCS v6.28 theorem/proof audit.

All checks use arbitrary-precision Python integers/Fraction, and are mathematical
correctness checks only. They are not residue-only runtime benchmarks.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction
from random import Random
import json, math
from pathlib import Path

OUT=Path(__file__).resolve().parent

def gen_primes(n):
    ans=[];t=2
    while len(ans)<n:
        if all(t%p for p in ans if p*p<=t):ans.append(t)
        t+=1
    return ans
P=gen_primes(42)
L=[1]
B=[None,0]
for k,p in enumerate(P,1):
    L.append(L[-1]*p)
    if k>1:B.append(B[k-1]+L[k-1])

def level(x):
    assert x>=0
    k=1
    while x>=B[k]+L[k]: k+=1
    return k

def crt_coeffs(x,k):
    M=L[k]
    al=[]
    for p in P[:k]:
        Mi=M//p
        ai=(x-B[k])%p
        al.append((ai*pow(Mi,-1,p))%p)
    return al

def fixed_rank(al,k,F):
    Q=1<<F
    V=sum((Q*a)//p for a,p in zip(al,P[:k]))
    return V//Q

def exact_rank_oracle(x,k,al):
    M=L[k]
    numerator=sum(a*(M//p) for a,p in zip(al,P[:k]))
    d=x-B[k]
    assert (numerator-d)%M==0
    return (numerator-d)//M

def shadow_rank(x,k,al,shadow_index=0):
    M=L[k];r=P[k+shadow_index]
    dr=(x-B[k])%r
    return ((sum(a*((M//p)%r) for a,p in zip(al,P[:k]))-dr)*pow(M,-1,r))%r

@dataclass(frozen=True)
class Word:
    x:int;k:int;al:tuple[int,...];rho:int

def word(x):
    k=level(x)
    al=tuple(crt_coeffs(x,k))
    rho=fixed_rank(al,k,(k*L[k]).bit_length())
    assert rho==exact_rank_oracle(x,k,al)
    assert rho==shadow_rank(x,k,al)
    return Word(x,k,al,rho)

def bounds(w,F):
    Q=1<<F
    V=sum((Q*a)//p for a,p in zip(w.al,P[:w.k]))
    return Fraction(V,Q)-w.rho,Fraction(V+w.k,Q)-w.rho

def add_intervals(U,V): return U[0]+V[0],U[1]+V[1]
def mul_intervals(U,V):
    values=[a*b for a in U for b in V]
    return min(values),max(values)
def scale_interval(name,a,b,F):
    ua=bounds(a,F)
    if name=='div': return ua
    ub=bounds(b,F)
    if name=='cmp': return ua[0]-ub[1],ua[1]-ub[0]
    if name=='add':
        rr=Fraction(L[b.k],L[a.k])
        return ua[0]+rr*ub[0],ua[1]+rr*ub[1]
    if name=='sub':
        rr=Fraction(L[b.k],L[a.k])
        return ua[0]-rr*ub[1],ua[1]-rr*ub[0]
    if name=='mul':
        xbounds=add_intervals((Fraction(B[a.k],L[a.k]),)*2,ua)
        ybounds=add_intervals((Fraction(B[b.k],L[b.k]),)*2,ub)
        return mul_intervals(xbounds,ybounds)
    raise ValueError(name)

def exact_scale(name,a,b,T,H,expected):
    F=4
    direct=False
    for step in range(22):
        lo,hi=scale_interval(name,a,b,F)
        if lo>=T:
            ans=True;break
        if hi<T:
            ans=False;break
        if H*(hi-lo)<1:
            num=-(-lo.numerator*H//lo.denominator) # ceil(H*lo)
            assert Fraction(num,H)>=lo and Fraction(num,H)<=hi
            assert num==expected*H,(name,a.x,b.x,F,num,expected*H)
            ans=Fraction(num,H)>=T
            direct=True
            break
        F*=2
    else:
        raise AssertionError(f'no convergence for {name} {a} {b}')
    assert ans==(expected>=T),(name,a.x,b.x,T,expected,F)
    return direct,F

checks={'rank_exhaustive':0,'rank_random':0,'boundary_exact':0,'scale_cmp':0,'scale_add':0,'scale_sub':0,'scale_div':0,'scale_mul':0,'sub_exact_mean':0,
        'lattice_stopping':0,'max_precision_F':0,'precision_bound_checks':0}
precision_counts={}
def count(name,ret):
    checks[name]+=1
    use_lattice,F=ret
    if use_lattice:checks['lattice_stopping']+=1
    checks['max_precision_F']=max(checks['max_precision_F'],F)
    precision_counts[str(F)]=precision_counts.get(str(F),0)+1

# Exhaustive rank checks across multiple canonical blocks.
for x in range(2558):
    a=word(x)
    checks['rank_exhaustive']+=1

# Arbitrary independently sampled pairs and exact scale predicate evaluations.
rng=Random(6272026)
for _ in range(2500):
    k=rng.randrange(1,18);ell=rng.randrange(1,18)
    x=B[k]+rng.randrange(L[k]); y=B[ell]+rng.randrange(L[ell])
    wa,wb=word(x),word(y)
    checks['rank_random']+=2
    if k>=ell:
        A,C=wa,wb
    else:
        A,C=wb,wa
    h=A.k;j=C.k
    E=Fraction((A.x-B[h])+(C.x-B[j]),L[h]);T=Fraction(L[h]-B[j],L[h])
    count('scale_add',exact_scale('add',A,C,T,L[h],E))
    if h>=j+2:
        E=Fraction((A.x-B[h])-(C.x-B[j]),L[h]);T=Fraction(B[j],L[h]);
        count('scale_sub',exact_scale('sub',A,C,T,L[h],E))
    if k==ell:
        E=Fraction(x-y,L[k]);T=Fraction(0)
        count('scale_cmp',exact_scale('cmp',wa,wb,T,L[k],E))
    if k>=2:
        E=Fraction(x-B[k],L[k]);T=Fraction(B[k],L[k])
        count('scale_div',exact_scale('div',wa,wa,T,L[k],E))
    # Product comparison uses exact power-of-primes lattice denominator.
    prod=x*y
    m=level(prod)
    E=Fraction(prod,L[k]*L[ell])
    for target_m in {m,min(m+1,len(P)),max(1,m-1)}:
        T=Fraction(B[target_m],L[k]*L[ell]);
        count('scale_mul',exact_scale('mul',wa,wb,T,L[k]*L[ell],E))

# Exactly-on-boundary cases: ordinary dyadic interval comparisons need not terminate.
for k in range(1,15):
    A=B[k]+(L[k]-B[k])//2
    assert level(A)==k
    a=word(A)
    E=Fraction((2*(A-B[k])),L[k]);T=Fraction(L[k]-B[k],L[k])
    count('scale_add',exact_scale('add',a,a,T,L[k],E))
    checks['boundary_exact']+=1
    if k>=2:
        X=2*B[k]
        assert level(X)==k
        wx=word(X)
        E=Fraction(X-B[k],L[k]);T=Fraction(B[k],L[k]);
        count('scale_div',exact_scale('div',wx,wx,T,L[k],E))
        checks['boundary_exact']+=1
    for j in range(1,k-1):
        aa=B[k]+B[j];cc=B[j]
        wa,wc=word(aa),word(cc)
        assert wa.k==k and wc.k==j
        E=Fraction((aa-B[k])-(cc-B[j]),L[k]);T=Fraction(B[j],L[k]);
        count('scale_sub',exact_scale('sub',wa,wc,T,L[k],E))
        checks['boundary_exact']+=1

# Same-level SUB exact expected boundary questions, independent of big-pair enumeration.
from fractions import Fraction
subexpect=[]
for k in range(2,25):
    M=L[k]
    def p_under(T):
        return Fraction((2*T-1)*M-T*(T-1),M*M)
    exact=Fraction(1)+sum((p_under(B[j]) for j in range(3,k+1)),Fraction(0))
    bound=Fraction(1)+Fraction(8,P[k-1])
    assert exact<=bound
    scaled=(exact-1)*P[k-1]
    subexpect.append({'k':k,'p_k':P[k-1],'E_C':round(float(exact),10),'p_k_times_excess':round(float(scaled),9)})
    checks['sub_exact_mean']+=1

# Check the asymptotic bit-precision sufficiency bound for each predicate.
for _ in range(500):
    k=rng.randrange(1,18); ell=rng.randrange(1,18)
    x=B[k]+rng.randrange(L[k]); y=B[ell]+rng.randrange(L[ell]); wx=word(x); wy=word(y)
    A,C=(wx,wy) if k>=ell else (wy,wx)
    candidates=[('add',A,C,L[A.k]),('mul',wx,wy,L[k]*L[ell]),('div',wx,wx,L[k])]
    if k==ell:candidates.append(('cmp',wx,wy,L[k]))
    if A.k>=C.k+2:candidates.append(('sub',A,C,L[A.k]))
    for name,a,b,H in candidates:
        F=(4*H*(a.k+b.k)).bit_length()
        lo,hi=scale_interval(name,a,b,F)
        assert H*(hi-lo)<1,(name,k,ell,F,H*(hi-lo))
        checks['precision_bound_checks']+=1

# Check exact expected value formula via direct enumeration for small k.
for k in range(1,5):
    M=L[k]
    total=0
    for u in range(M):
        for v in range(M):
            d=abs(u-v)
            # Independent execution of the descending search, not a second form
            # of the expectation formula. B_1=0 is never queried.
            c=0
            for j in range(k,1,-1):
                c+=1
                if d>=B[j]:
                    break
            total+=c
    ex=Fraction(total,M*M)
    formula=(Fraction(0) if k==1 else Fraction(1)+sum((Fraction((2*B[j]-1)*M-B[j]*(B[j]-1),M*M) for j in range(3,k+1)),Fraction(0)))
    assert ex==formula,(k,ex,formula)

result={'status':'PASS','checks':checks,'lattice_precision_histogram':precision_counts,
        'mean_boundary_questions':subexpect,
        'caveat':'Exact integers/Fraction verification only; not a cost or hardware benchmark. Lattice branch may effectively compute a full-width integer.'}
(OUT/'v628_corrected_checks.json').write_text(json.dumps(result,indent=2,ensure_ascii=False))
print('PASS',json.dumps(checks))
print('Sub example',subexpect[1],subexpect[8],subexpect[15],subexpect[-1])
