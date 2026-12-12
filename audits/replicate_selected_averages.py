#!/usr/bin/env python3
"""Independent re-sampling of selected supplement averages (not historical exact rerun)."""
from __future__ import annotations
import json, random, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from pprns_core import first_primes, PPRNSContext, product_level_from_values

N = 10000
rng = random.Random(65620261212)
ps = first_primes(234)
rank = []
for k in (5, 10, 20, 50, 100, 234):
    mods = ps[:k]
    correct12 = correct16 = 0
    for _ in range(N):
        alpha = [rng.randrange(p) for p in mods]
        F12 = sum((4096*a)//p for a,p in zip(alpha,mods))
        F16 = sum((65536*a)//p for a,p in zip(alpha,mods))
        correct12 += (F12//4096 == (F12+k-1)//4096)
        correct16 += (F16//65536 == (F16+k-1)//65536)
    rank.append(dict(k=k, n=N, certified_F12=correct12,
                     percentage_F12=round(correct12/N*100,3),
                     certified_F16=correct16,
                     percentage_F16=round(correct16/N*100,3)))

ctx = PPRNSContext(32)
k = 10
depth = []
for _ in range(N):
    x = ctx.B[k] + rng.randrange(ctx.L[k])
    y = ctx.B[k] + rng.randrange(ctx.L[k])
    result_level, digits = product_level_from_values(x, y, ctx)
    assert result_level == ctx.level(x*y)
    depth.append(digits)
report = dict(status='PASS', seed=65620261212, rank_certificate_samples=rank,
              mul_refinement=dict(level=10, samples=N,
                depth1_count=depth.count(1),
                depth1_percent=round(depth.count(1)/N*100,3),
                mean_depth=round(sum(depth)/N,6)),
              notes='Independent re-sampling with fixed new seed. Not original historical draws.')
Path(__file__).with_name('selected_average_replication.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
