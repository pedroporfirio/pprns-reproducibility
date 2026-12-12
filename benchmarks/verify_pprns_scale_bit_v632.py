#!/usr/bin/env python3
"""Exhaustive and randomized exact-arithmetic checks for v6.32.
Only tests algorithmic correctness on finite inputs; not asymptotic complexity proofs.
"""
from benchmark_scale_cost_v632 import Context,dyadic_cert,direct_crt
import random,json
from pathlib import Path

def check_case(c,a,b):
    e=(a[2]+b[2]+c['B']>=c['M'])
    methods=[direct_crt(c,a[0],b[0]),dyadic_cert(c,a[0],b[0],shadow_rank=False)[0],dyadic_cert(c,a[0],b[0],a[1],b[1],True)[0]]
    assert methods==[e,e,e],(c['k'],a,b,e,methods)

if __name__=='__main__':
    rng=random.Random(20261119)
    ctx=Context(128)
    stat={}
    for k in range(2,5):
        c=ctx.constants(k)
        ctx.init_thresholds(k,[4,8,16,32,64,128])
        n=0
        tuples=[ctx.test_input(k,d) for d in range(c['M'])]
        for a in tuples:
            for b in tuples:
                check_case(c,a,b)
                n+=1
        stat[f'exhaustive_k{k}']=n
    n=0
    for k in [5,7,10,20,40,80,128]:
        c=ctx.constants(k)
        ctx.init_thresholds(k,[2**t for t in range(2,14)])
        for _ in range(2000):
            a=ctx.test_input(k,rng.randrange(c['M']))
            b=ctx.test_input(k,rng.randrange(c['M']))
            check_case(c,a,b)
            n+=1
    stat['random_equal_level_pairs']=n
    adv=0
    for k in [6,10,20,40,80,128]:
        c=ctx.constants(k)
        ctx.init_thresholds(k,[2**t for t in range(2,14)])
        for u,v in ((0,c['M']-c['B']),(0,c['M']-c['B']-1),(1,c['M']-c['B'])):
            check_case(c,ctx.test_input(k,u),ctx.test_input(k,v))
            adv+=1
    stat['adversarial_input_pairs']=adv
    stat['status']='PASS'
    print(json.dumps(stat,indent=2))
    (Path(__file__).resolve().parent/'pprns_v632_verification.json').write_text(json.dumps(stat,indent=2)+'\n')
