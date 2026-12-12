"""Independent executable audit of adaptive rank+scale certification.

Uses exact Python Fractions only to construct outward intervals and an
independent exact-integer oracle. It is not a formal proof or a hardware test.
"""
from bisect import bisect_right
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import random, json, statistics, platform

SEED=63420261120
rng=random.Random(SEED)
def primes(n):
    ps=[]
    q=2
    while len(ps)<n:
        if all(q%p for p in ps if p*p<=q):ps.append(q)
        q+=1
    return ps
P=primes(85)
L=[1];B=[None,0]
for p in P:
    L.append(L[-1]*p)
    B.append(B[-1]+L[-1])

def level(x):
    return bisect_right(B[1:],x)

def init_operand(x,k):
    M=L[k];dk=x-B[k]
    res=[x%p for p in P[:k]]
    alpha=[((r-B[k])%p)*pow(M//p,-1,p)%p for p,r in zip(P[:k],res)]
    RANK_ORACLE=(sum(a*(M//p) for p,a in zip(P[:k],alpha))-dk)//M
    return dict(x=x,k=k,alpha=alpha,rank=None,rank_oracle=RANK_ORACLE)

def absolute_interval(lo,hi):
    if lo>=0:return lo,hi
    if hi<=0:return -hi,-lo
    return F(0),max(-lo,hi)

def ceil_frac(z):return -((-z.numerator)//z.denominator)

def adaptive(x,k,y=None,l=None,typ='add',threshold=None,F0=4):
    assert k==level(x)
    if y is not None:assert l==level(y) and k>=l
    op=[init_operand(x,k)]
    if y is not None:op.append(init_operand(y,l))
    H=L[k]*L[l] if typ=='mul' else L[k]
    if typ in ('add','sub','abs'):
        oracle=F(x+({'add':1,'sub':-1,'abs':-1}[typ])*y,H)
        if typ=='abs':oracle=abs(oracle)
    elif typ=='mul':oracle=F(x*y,H)
    elif typ=='xnorm':oracle=F(x,H)
    else:raise ValueError(typ)
    Q=1<<F0;rounds=0
    while True:
        rounds+=1
        low=[];high=[]
        for o in op:
            j=o['k'];Af=sum(Q*a//p for a,p in zip(o['alpha'],P[:j]))
            if o['rank'] is None and Af//Q==(Af+j-1)//Q:
                o['rank']=Af//Q
                assert o['rank']==o['rank_oracle'],(typ,x,y,j,Q,Af,o)
            if o['rank'] is not None:
                low.append(F(Af,Q)-o['rank']+F(B[j],L[j]))
                high.append(F(Af+j,Q)-o['rank']+F(B[j],L[j]))
        if len(low)!=len(op):
            Q*=Q
            assert rounds<=25,'Rank did not terminate'
            continue
        xs=low[0],high[0]
        if typ=='xnorm':v0,v1=xs
        elif typ in ('add','sub','abs'):
            v0,v1=low[1]*F(L[l],L[k]),high[1]*F(L[l],L[k])
            if typ=='add':v0,v1=xs[0]+v0,xs[1]+v1
            else:
                v0,v1=xs[0]-v1,xs[1]-v0
                if typ=='abs':v0,v1=absolute_interval(v0,v1)
        else:
            v0,v1=xs[0]*low[1],xs[1]*high[1]
        assert v0<=oracle<=v1,('failed enclosing',typ,x,y,Q,v0,oracle,v1)
        decided='none'
        if v0>=threshold:answer=True;decided='interval_true'
        elif v1<threshold:answer=False;decided='interval_false'
        elif H*(v1-v0)<1:
            E=F(ceil_frac(H*v0),H)
            assert E==oracle,('lattice failed',typ,x,y,E,oracle,Q)
            answer=E>=threshold;decided='lattice'
        if decided!='none':
            assert answer==(oracle>=threshold),('wrong answer',typ,x,y,threshold,oracle,Q,decided)
            return dict(F=Q.bit_length()-1,rounds=rounds,decided=decided,
                        precision_above_rank_cutoff=any(Q>o['k']*L[o['k']] for o in op),
                        input_bits=max(L[o['k']].bit_length() for o in op))
        Q*=Q
        assert rounds<=25,('Scale did not terminate',typ,k,l,Q,rounds,'width',H*(v1-v0),'lo',v0,'hi',v1,'oracle',oracle,'thresh',threshold)

stats=[]
for k in range(2,35):
    for t in range(35):
        l=rng.randint(2,k)
        x=B[k]+rng.randrange(L[k]);y=B[l]+rng.randrange(L[l]);
        # Same shared precision and exact lattice; a >= b by level.
        stats.append(('add',k,adaptive(x,k,y,l,'add',F(B[k+1],L[k]))))
        stats.append(('sub',k,adaptive(x,k,y,l,'sub',F(B[k],L[k]))))
        j=rng.randint(2,k)
        stats.append(('abs',k,adaptive(x,k,y,l,'abs',F(B[j],L[k]))))
        m_lower=level(B[k]*B[l])
        stats.append(('mul',k,adaptive(x,k,y,l,'mul',F(B[m_lower+1],L[k]*L[l]))))
        stats.append(('xnorm',k,adaptive(x,k,typ='xnorm',threshold=F(B[k],L[k]))))

# Construct exact promotion and subtraction boundaries, including large k.
for k in list(range(2,15))+[20,30,40,55,70]:
    x=B[k];y=L[k]
    assert level(x)==k and level(y)==k and x+y==B[k+1]
    stats.append(('add_exact_boundary',k,adaptive(x,k,y,k,'add',F(B[k+1],L[k]))))
    j=max(2,k-1)
    x=B[k]+B[j];y=B[k]
    assert level(x)==k and level(y)==k and x-y==B[j]
    stats.append(('sub_exact_boundary',k,adaptive(x,k,y,k,'sub',F(B[j],L[k]))))
    stats.append(('abs_exact_boundary',k,adaptive(x,k,y,k,'abs',F(B[j],L[k]))))
# Multiplicative boundary x*y=B_3
stats.append(('mul_exact_boundary',2,adaptive(2,2,4,2,'mul',F(B[3],L[2]*L[2]))))

res={
 'status':'PASS',
 'seed':SEED,
 'n_queries':len(stats),
 'by_type':{},
 'max_precision':max(z['F'] for _,_,z in stats),
 'max_rounds':max(z['rounds'] for _,_,z in stats),
 'n_lattice_cases':sum(z['decided']=='lattice' for _,_,z in stats),
 'n_precision_above_sufficient_rank_bound':sum(z['precision_above_rank_cutoff'] for _,_,z in stats),
 'note':'Exact-integer/Fraction oracle validates adaptive rank and fixed-level-boundary scale predicates. The cutoff count denotes a precision comparison, not an eager fallback call. These tests are not a proof of asymptotic mean bit complexity.',
 'examples': {}
}
for typ in sorted(set(x[0] for x in stats)):
    sub=[z for nm,k,z in stats if nm==typ]
    res['by_type'][typ]={
      'samples':len(sub),
      'mean_precision':round(statistics.mean(z['F'] for z in sub),2),
      'max_precision':max(z['F'] for z in sub),
      'lattice_cases':sum(z['decided']=='lattice' for z in sub),
      'precision_above_sufficient_rank_bound':sum(z['precision_above_rank_cutoff'] for z in sub),
    }
for k in [5,10,20,30]:
    sub=[z for nm,j,z in stats if j==k and nm=='add']
    res['examples'][str(k)]={'mean_add_precision':round(statistics.mean(z['F'] for z in sub),2),'bit_length_Lk':L[k].bit_length()}

out=Path(__file__).with_name('audit_adaptive_cert_results.json')
out.write_text(json.dumps(res,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(res,indent=2,ensure_ascii=False))
