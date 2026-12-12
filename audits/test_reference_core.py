#!/usr/bin/env python3
"""Deterministic external smoke/regression checks for pprns_core (December 2026).

Uses Python exact integers as oracles. Not a formal proof and not a benchmark.
"""
from __future__ import annotations
import argparse, json, random, sys
from math import gcd, lcm
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import pprns_core as P

def check(full:bool)->dict:
    c=P.CTX; counts={}
    def inc(name,n=1): counts[name]=counts.get(name,0)+n
    for x in range(5001):
        a=P.encode_mag(x)
        assert len(a.residues)==a.level
        assert c.B[a.level] <= x <= c.ends[a.level]
        assert P.decode_mag(a)==x
        inc('unsigned_encode_decode')
        for q in (2,3,5,7,11,13,16,17,31):
            assert P.mod_query(a,q)==x%q
            inc('base_extension_queries')
        if x:
            assert P.decode_mag(P.dec_mag(a))==x-1
            inc('predecessor')
        assert P.decode_mag(P.inc_mag(a))==x+1
        inc('successor')
        h,r=P.divmod2_mag(a)
        assert (P.decode_mag(h),r)==divmod(x,2)
        inc('divide_by_two')
    for x in range(-5000,5001):
        a=P.encode_signed(x)
        assert P.decode_signed(a)==x
        assert P.decode_signed(P.inc_signed(a))==x+1
        assert P.decode_signed(P.dec_signed(a))==x-1
        q,r=P.divmod2_signed(a)
        assert P.decode_signed(q)*2+r==x and abs(r)<2
        assert r==0 or (r>0)==(x>0)
        inc('signed_unary')
    lo,hi=(-100,100) if full else (-30,30)
    for x in range(lo,hi+1):
        a=P.encode_signed(x)
        for y in range(lo,hi+1):
            b=P.encode_signed(y)
            assert P.decode_signed(P.add_signed(a,b))==x+y
            assert P.decode_signed(P.sub_signed(a,b))==x-y
            assert P.decode_signed(P.mul_signed(a,b))==x*y
            assert P.cmp_signed(a,b)==((x>y)-(x<y))
            inc('signed_binary_pairs')
    rng=random.Random(65620261212)
    for _ in range(1200 if full else 160):
        k=rng.randint(1,15);l=rng.randint(1,15)
        x=c.B[k]+rng.randrange(c.L[k]);y=c.B[l]+rng.randrange(c.L[l])
        a=P.encode_mag(x);b=P.encode_mag(y)
        assert P.decode_mag(P.add_mag(a,b))==x+y
        assert P.decode_mag(P.mul_mag(a,b))==x*y
        larger,smaller=(a,b) if x>=y else (b,a)
        assert P.decode_mag(P.sub_mag(larger,smaller))==abs(x-y)
        assert P.cmp_mag(a,b)==((x>y)-(x<y))
        inc('large_random_pairs')
    mods=[2,3,4,5,6,7]
    L=1
    for k,m in enumerate(mods,1):
        L=lcm(L,m)
        patterns={tuple(x%n for n in mods[:k]) for x in range(L)}
        assert len(patterns)==L
        for residues in patterns:
            assert all((residues[i]-residues[j])%gcd(mods[i],mods[j])==0 for i in range(k) for j in range(k))
        inc('noncoprime_prefixes')
    return dict(status='PASS',seed=65620261212,full=full,counts=counts,checks_total=sum(counts.values()),scope='Exact integer oracle; finite checks only')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--full',action='store_true');args=ap.parse_args()
    res=check(args.full)
    print(json.dumps(res,sort_keys=True,indent=2))
