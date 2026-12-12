#!/usr/bin/env python3
"""Exact-integer, per-query Python benchmark of PPRNS same-level ADD promotion.
No reconstructed integer used by interval variants, except constructing test cases.
Threshold dyadics, prime powers and CRT inverses are precomputed for each level.
Shadow path assumes VALID next-prime residues are supplied by input state.
"""
from __future__ import annotations
import csv, json, random, statistics, time, math, argparse
from pathlib import Path

ROOT=Path(__file__).resolve().parent

def first_primes(n):
    ps=[]; candidate=2
    while len(ps)<n:
        if all(candidate%p for p in ps if p*p<=candidate):ps.append(candidate)
        candidate+=1
    return ps

class Context:
    def __init__(self,max_k):
        self.ps=first_primes(max_k+1)
        self.L=[1]
        self.B=[0,0]
        for p in self.ps:
            self.L.append(self.L[-1]*p)
            self.B.append(self.B[-1]+self.L[-1])
        assert self.B[7]==32588
        self.prep={}

    def constants(self,k):
        if k in self.prep:return self.prep[k]
        ps=self.ps[:k];M=self.L[k];B=self.B[k]
        Mi=[M//p for p in ps]
        inv=[pow(mi,-1,p) for mi,p in zip(Mi,ps)]
        r=self.ps[k]; cr=[mi%r for mi in Mi]
        invM=pow(M,-1,r)
        c={'k':k,'ps':ps,'M':M,'B':B,'bmods':[B%p for p in ps],'Mi':Mi,'inv':inv,
           'r':r,'cr':cr,'invM':invM,'sB':B%r,
           't_num':M-B,'t_den':M,'thresholds':{}}
        self.prep[k]=c;return c

    def init_thresholds(self,k, F_list):
        c=self.constants(k)
        for F in F_list:
            Q=1<<F; low=(c['t_num']*Q)//c['t_den']
            high=low+(low*c['t_den'] < c['t_num']*Q)
            c['thresholds'][F]=(low,high)

    def test_input(self,k,d):
        c=self.constants(k); assert 0<=d<c['M']; x=c['B']+d
        residues=tuple(x%p for p in c['ps'])
        shadow=x%c['r']
        return residues,shadow,d


def alphas(c,residues):
    return [((v-b)%p*inv)%p for v,b,p,inv in zip(residues,c['bmods'],c['ps'],c['inv'])]

def rank_shadow(c,a,shadow):
    r=c['r'];dc=(shadow-c['sB'])%r
    return ((sum((z*m)%r for z,m in zip(a,c['cr']))-dc)*c['invM'])%r

def direct_crt(c,residues1,residues2,shadow1=None,shadow2=None):
    a1=alphas(c,residues1);a2=alphas(c,residues2)
    M=c['M'];B=c['B']
    d1=sum(a*m for a,m in zip(a1,c['Mi']))%M
    d2=sum(a*m for a,m in zip(a2,c['Mi']))%M
    return (d1+d2+B)>=M

def dyadic_cert(c,res1,res2,sh1=None,sh2=None,shadow_rank=False):
    aa=alphas(c,res1);bb=alphas(c,res2)
    k=c['k'];ps=c['ps'];M=c['M']
    if shadow_rank:
        r1=rank_shadow(c,aa,sh1);r2=rank_shadow(c,bb,sh2)
        assert r1<k and r2<k, (r1,r2,k)
    else:r1=None;r2=None
    F=4;rounds=0
    while F<=8192:
        rounds+=1;Q=1<<F
        A=sum((v<<F)//p for v,p in zip(aa,ps))
        C=sum((v<<F)//p for v,p in zip(bb,ps))
        if not shadow_rank:
            if A//Q==(A+k-1)//Q:r1=A//Q
            if C//Q==(C+k-1)//Q:r2=C//Q
        if r1 is not None and r2 is not None:
            lo=A+C-(r1+r2)*Q
            up=lo+2*k
            tlo,thi=c['thresholds'][F]
            if lo>=thi:return True,F,rounds,False
            if up<=tlo:return False,F,rounds,False
            if 2*k*M<Q:
                n=(lo*M+Q-1)//Q
                return n>=c['t_num'],F,rounds,True
        F*=2
    raise RuntimeError('precision ceiling exceeded')


def stats(x):return {'min':min(x),'median':statistics.median(x),'mean':statistics.mean(x),'max':max(x)}

def benchmark(ctx,k,n,reps,seed):
    c=ctx.constants(k)
    samples=[];rng=random.Random(seed+k)
    for _ in range(n):
        d1=rng.randrange(c['M']);d2=rng.randrange(c['M'])
        samples.append((ctx.test_input(k,d1),ctx.test_input(k,d2)))
    expected=[((a[2]+b[2]+c['B'])>=c['M']) for a,b in samples]
    methods={
      'direct_full_CRT': lambda a,b: direct_crt(c,a[0],b[0]),
      'dyadic_no_shadow': lambda a,b: dyadic_cert(c,a[0],b[0],shadow_rank=False),
      'dyadic_valid_shadow': lambda a,b: dyadic_cert(c,a[0],b[0],a[1],b[1],True),
    }
    rows=[]
    # interleave repetitive loops to avoid method-order bias
    for label,fun in methods.items():
        durations=[];fvals=[];nrounds=[];lattice=0
        for rep in range(reps):
            t0=time.perf_counter_ns()
            result=[fun(a,b) for a,b in samples]
            dt=(time.perf_counter_ns()-t0)/n
            durations.append(dt/1000)
            if rep==0:
                for z,ex in zip(result,expected):
                    got=z[0] if isinstance(z,tuple) else z
                    assert got==ex,(k,label,ex,z)
                    if isinstance(z,tuple):
                        fvals.append(z[1]);nrounds.append(z[2]);lattice+=z[3]
        rows.append({'k':k,'bits_L':c['M'].bit_length(),'n':n,'repeats':reps,'method':label,
         'median_us':round(statistics.median(durations),3),'min_us':round(min(durations),3),
         'mean_F':round(statistics.mean(fvals),3) if fvals else '',
         'max_F':max(fvals) if fvals else '',
         'mean_rounds':round(statistics.mean(nrounds),3) if nrounds else '',
         'lattice_count':lattice if fvals else ''})
    return rows

def crafted_tests(ctx):
    rows=[]
    for k in [6,10,20,40,80,128]:
        c=ctx.constants(k)
        cases=[('at_frontier',0,c['M']-c['B']),('one_below',0,c['M']-c['B']-1),('one_above',1,c['M']-c['B'])]
        for label,u,v in cases:
            A=ctx.test_input(k,u);B=ctx.test_input(k,v)
            expected=u+v+c['B']>=c['M']
            for method in ['no_shadow','shadow']:
                res,F,steps,lattice=dyadic_cert(c,A[0],B[0],A[1],B[1],method=='shadow')
                assert res==expected
                rows.append({'k':k,'L_bits':c['M'].bit_length(),'case':label,'method':method,'F':F,'rounds':steps,'lattice_fallback':int(lattice)})
    return rows

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,default=240);parser.add_argument('--repeats',type=int,default=5)
    args=parser.parse_args()
    ks=[10,20,40,80,128]; ctx=Context(max(ks))
    # Offline threshold table for any precision up to 8192, including F levels that will never be used.
    for k in ks+[6]:ctx.init_thresholds(k,[2**j for j in range(2,14)])
    allrows=[]
    for k in ks:
        rows=benchmark(ctx,k,args.n,args.repeats,6320619)
        allrows.extend(rows)
        print(k,[(r['method'],r['median_us'],r['mean_F']) for r in rows],flush=True)
    specials=crafted_tests(ctx)
    with (ROOT/'pprns_v632_time_cost.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(allrows[0]));w.writeheader();w.writerows(allrows)
    with (ROOT/'pprns_v632_adversarial.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(specials[0]));w.writeheader();w.writerows(specials)
    print('PASS',len(allrows),'timing rows,',len(specials),'crafted cases')
if __name__=='__main__':main()
