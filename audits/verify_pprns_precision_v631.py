#!/usr/bin/env python3
"""Independent exact-arithmetic audit of adaptive CRT rank / scale precision.
No floating point or reconstructed operand is used in the certificates.
Inputs are generated from exact integers solely as a correctness oracle.
"""
import bisect
import csv
import math
import random
import statistics
from dataclasses import dataclass
from pathlib import Path

OUT = Path(__file__).resolve().parent

def primes(n):
    p, c = [], 2
    while len(p) < n:
        if all(c % d for d in p if d*d <= c):
            p.append(c)
        c += 1
    return p

class Context:
    def __init__(self, n=300):
        self.ps=primes(n)
        self.L=[1]
        self.B=[0,0]
        for p in self.ps:
            self.L.append(self.L[-1]*p)
            self.B.append(self.B[-1]+self.L[-1])
        # index B[1]=0; B[k+1] constructed as previous B + previous L
        assert self.B[2]==2 and self.B[3]==8 and self.B[7]==32588
        self.inv={}
    def prep(self,k):
        if k not in self.inv:
            M=self.L[k]
            self.inv[k]=[pow(M//p,-1,p) for p in self.ps[:k]]
        return self.inv[k]
    def level(self,x):
        assert x>=0
        # B has B[1]..B[n+1]
        return bisect.bisect_right(self.B,x)-1
    def state(self,k,d):
        M=self.L[k]; assert 0<=d<M
        x=self.B[k]+d
        pis=self.ps[:k]
        alphas=[((x % p-self.B[k]) % p * v) % p for p,v in zip(pis,self.prep(k))]
        return S(k,x,d,M,self.B[k],pis,alphas)

@dataclass
class S:
    k:int; x:int; d:int; M:int; B:int; p:list; a:list
    def rank_exact_for_audit_only(self):
        return sum(aa*(self.M//pp) for aa,pp in zip(self.a,self.p))//self.M
    def fixed(self,F):
        Q=1<<F
        A=sum((aa*Q)//pp for aa,pp in zip(self.a,self.p))
        lo_rank=A//Q
        hi_rank=(A+self.k-1)//Q
        rank=(lo_rank if lo_rank==hi_rank else None)
        if not any(self.a):
            rank=0
        if rank is None:
            return None
        lo = max(self.B*Q,self.B*Q+self.M*(A-rank*Q))
        hi = min((self.B+self.M-1)*Q,self.B*Q+self.M*(A+self.k-rank*Q))
        assert lo <= self.x*Q <= hi, (self.k, F, lo, hi, self.x*Q)
        assert rank == self.rank_exact_for_audit_only()
        return lo,hi,rank

def compare_exact_interval(lo,hi,Q,T,actual):
    """E absolute integer with enclosure [lo,hi]/Q, threshold integer."""
    if lo>=T*Q:
        assert actual>=T; return True
    if hi<T*Q:
        assert actual<T; return False
    if hi-lo<Q:
        n=(lo+Q-1)//Q
        assert n==actual, (n,actual,hi-lo,Q)
        return n>=T
    return None

def finish_case(ctx,A,B):
    k,ell=A.k,B.k
    assert k>=ell>=2
    z=A.x*B.x
    mn=ctx.level(A.B*B.B)
    mx=ctx.level((A.B+A.M-1)*(B.B+B.M-1))
    assert 0<=mx-mn<=2
    boundaries=[ctx.B[j] for j in range(mn+1,mx+1)]
    tests={
       'rank_A':None,'rank_B':None,
       'cmp': None if k==ell and A.x!=B.x else 0,
       'add':None,
       'sub_top':None if k==ell and A.x!=B.x else 0,
       'div2':None,
       'mul_window':None if boundaries else 0,
    }
    # loop over F doubling; always evaluate rank certificates even if tests can stop earlier
    for F in [4,8,16,32,64,128,256,512,1024,2048,4096,8192]:
        fa=A.fixed(F)
        fb=B.fixed(F)
        if fa and tests['rank_A'] is None:tests['rank_A']=F
        if fb and tests['rank_B'] is None:tests['rank_B']=F
        if fa and fb:
            ax,au,_=fa
            bx,bu,_=fb
            Q=1<<F
            if tests['cmp'] is None:
                v=compare_exact_interval(ax-bu,au-bx,Q,0,A.x-B.x)
                if v is not None:
                    assert v==(A.x>=B.x)
                    tests['cmp']=F
            if tests['add'] is None:
                v=compare_exact_interval(ax+bx,au+bu,Q,ctx.B[k+1],A.x+B.x)
                if v is not None:
                    assert v==(A.x+B.x>=ctx.B[k+1]);tests['add']=F
            if tests['sub_top'] is None:
                if A.x>B.x:
                    lo,hi=ax-bu,au-bx
                else:
                    lo,hi=bx-au,bu-ax
                v=compare_exact_interval(lo,hi,Q,A.B,abs(A.x-B.x))
                if v is not None:
                    assert v==(abs(A.x-B.x)>=A.B)
                    tests['sub_top']=F
            if tests['div2'] is None:
                v=compare_exact_interval(ax,au,Q,2*A.B,A.x)
                if v is not None:
                    assert v==(A.x//2>=A.B)
                    tests['div2']=F
            if tests['mul_window'] is None:
                xlo,xhi=max(ax,0),max(au,0)
                ylo,yhi=max(bx,0),max(bu,0)
                okay=True
                for T in boundaries:
                    v=compare_exact_interval(xlo*ylo,xhi*yhi,Q*Q,T,z)
                    if v is None:okay=False
                    else: assert v==(z>=T)
                if okay:tests['mul_window']=F
        if all(v is not None for v in tests.values()):
            return tests
    raise AssertionError('exceeded precision budget')

def p95(xs):
    arr=sorted(xs);return arr[math.ceil(.95*len(arr))-1]

def main():
    ctx=Context(300)
    rng=random.Random(20261119)
    settings=[(6,6),(10,10),(20,20),(40,40),(80,80),(80,20),(128,128),(128,32)]
    rows=[]
    for k,ell in settings:
        result=[]
        n=400 if k<=20 else 300
        for i in range(n):
            A=ctx.state(k,rng.randrange(ctx.L[k]))
            B=ctx.state(ell,rng.randrange(ctx.L[ell]))
            result.append(finish_case(ctx,A,B))
        for op in result[0]:
            vals=[r[op] for r in result]
            rows.append(dict(k=k,ell=ell,operation=op,n=n,mean_F=round(statistics.mean(vals),3),median_F=statistics.median(vals),p95_F=p95(vals),max_F=max(vals),fraction_no_query=round(sum(v==0 for v in vals)/n,4)))
        print('uniform',k,ell,[(op,round(statistics.mean([z[op] for z in result]),1)) for op in ('rank_A','add','mul_window')],flush=True)
    # crafted equal-threshold ADD and near-rank-boundary offsets: compare typical vs worst-case exact equality
    special=[]
    for k in [6,10,20,40,80,128]:
        M=ctx.L[k]
        A=ctx.state(k,0)
        B=ctx.state(k,M-ctx.B[k])
        assert A.x+B.x==ctx.B[k+1]
        c=finish_case(ctx,A,B)
        special.append(dict(k=k,Lk_bits=M.bit_length(),case='ADD equality',F_add=c['add'],F_rank_A=c['rank_A'],F_rank_B=c['rank_B']))
        near=ctx.state(k,1)
        c=finish_case(ctx,near,B)
        special.append(dict(k=k,Lk_bits=M.bit_length(),case='rank offset 1',F_add=c['add'],F_rank_A=c['rank_A'],F_rank_B=c['rank_B']))
    with (OUT/'pprns_v631_precision_random.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    with (OUT/'pprns_v631_precision_boundaries.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(special[0]));w.writeheader();w.writerows(special)
    print('boundary cases', special,flush=True)
    print('PASS', sum((400 if k<=20 else 300) for k,ell in settings),'random operand pairs; and',len(special),'crafted boundary cases',flush=True)

if __name__=='__main__':main()
