"""Independent spot/exhaustive checks of claims revised for v6.28.
Exact integer arithmetic; no performance claim.
"""
from fractions import Fraction
from random import Random
from math import prod
from collections import Counter
import json

P=[]
n=2
while len(P)<40:
    if all(n%d for d in range(2,int(n**.5)+1)):
        P.append(n)
    n+=1
L=[1]
B=[None,0]
for k,p in enumerate(P,1):
    L.append(L[-1]*p)
    if k>1: B.append(B[k-1]+L[k-1])

def level(x):
    assert x>=0
    k=1
    while x>=B[k+1]: k+=1
    return k

def mrs(d,k):
    q=[]
    for i in range(k):
        q.append(d%P[i]); d//=P[i]
    assert d==0
    return q

def loc_queries(d,k):
    # test descending boundaries only through B_2; no redundant B_1=0 test.
    if k==1:return 0
    q=0
    for j in range(k,1,-1):
        q+=1
        if d>=B[j]:break
    return q

def triangular_under(T,M):
    return Fraction((2*T-1)*M-T*(T-1),M*M)

checks=Counter()
examples=[]
# Basic geometry, signs, all-k small exhaustive tests
for k in range(1,8):
    assert B[k]<=L[k]
    for j in range(1,k): assert B[j+1]==B[j]+L[j]
    checks['block_properties']+=1

for k in range(1,6):
    M=L[k]
    # Exhaustively compare direct query execution vs closed formula; no tautological test.
    if M<=210:
        qs=sum(loc_queries(abs(u-v),k) for u in range(M) for v in range(M))
        empirical=Fraction(qs,M*M)
        if k==1:formula=Fraction(0)
        else:formula=Fraction(1)+sum((triangular_under(B[j],M) for j in range(3,k+1)),Fraction(0))
        assert empirical==formula,(k,empirical,formula)
        checks['sub_exact_levels']+=1
        examples.append({'k':k,'mean':float(formula),'fraction':str(formula)})
    if k>=2:
        formula=Fraction(1)+sum((triangular_under(B[j],M) for j in range(3,k+1)),Fraction(0))
        assert formula<=Fraction(1)+Fraction(8,P[k-1])
        checks['sub_upper_bound']+=1

# Algebraic and analytic theorems: exhaustive small k, random large
rng=Random(28112026)
for k in range(1,7):
    M=L[k]
    points=range(B[k],B[k+1]) if M<=210 else [B[k]+rng.randrange(M) for _ in range(500)]
    for x in points:
        assert level(x)==k
        d=x-B[k]
        q=mrs(d,k)
        assert sum(q[i]*L[i] for i in range(k))==d
        residues=[x%p for p in P[:k]]
        assert q[0]==residues[0]
        rho_coeff=[]
        for i,p in enumerate(P[:k]):
            Mi=M//p
            rho_coeff.append(((d%p)*pow(Mi,-1,p))%p)
        N=sum(a*(M//p) for a,p in zip(rho_coeff,P[:k]))
        rho=(N-d)//M
        assert 0<=rho<k
        for j in [k,k+1]:
            r=P[j]
            shadow=x%r
            s=((sum(a*((M//p)%r) for a,p in zip(rho_coeff,P[:k])) - ((shadow-B[k])%r))*pow(M,-1,r))%r
            assert s==rho
        F=(k*M).bit_length()
        Q=1<<F
        Af=sum(Q*a//p for a,p in zip(rho_coeff,P[:k]))
        assert Af//Q==rho
        checks['crt_mrs_shadow_rank']+=1

# SUB hierarchical branches and ADD window exact
for k in range(1,7):
    x_cases=range(B[k],B[k+1]) if L[k]<=210 else [B[k]+rng.randrange(L[k]) for _ in range(200)]
    for x in x_cases:
      for ell in range(1,k+1):
        ys=[B[ell],B[ell+1]-1,B[ell]+rng.randrange(L[ell])]
        for y in ys:
          if x<y:continue
          d=x-y
          j=level(d)
          if k>=ell+2:
            assert j in (k-1,k)
            assert (j==k)==((x-B[k])-(y-B[ell])>=B[ell])
          if k==ell+1:
            delta=(x-B[k])-(y-B[ell])
            if delta>=0:
              assert j in (ell,ell+1)
              assert (j==ell+1)==(delta>=B[ell])
          checks['sub_level_branches']+=1
          assert level(x+y) in (k,k+1)
          checks['add_level_window']+=1

# DIV2 and optional sign wrapping tests
for x in range(200000):
    k=level(x)
    if k>=2:
      assert level(x//2) in (k-1,k)
      assert (level(x//2)==k)==(x>=2*B[k])
      checks['div2_level']+=1

# Exact comparison-depth probability when all k digits equal: convention k inspected.
for k in range(1,5):
  M=L[k]
  if M>210:continue
  measured=Counter()
  for u in range(M):
    for v in range(M):
      qu=mrs(u,k);qv=mrs(v,k)
      d=k
      for t in range(k):
        if qu[k-1-t]!=qv[k-1-t]:
          d=t+1;break
      measured[d]+=1
  for t in range(1,k):
    tail=Fraction(sum(v for depth,v in measured.items() if depth>t),M*M)
    expected=Fraction(1,prod(P[k-t:k]))
    assert tail==expected,(k,t,tail,expected)
    checks['comparison_depth_tails']+=1

# Add carry transfer states and top-down decision exhaustively for k<=4
for k in range(1,5):
    M=L[k]
    if M>210:continue
    for u in range(M):
      for v in range(M):
        s=[i+j for i,j in zip(mrs(u,k),mrs(v,k))]
        c=s[0]//2
        for i in range(1,k):
          c=(s[i]+1+c)//P[i]
        assert (c>=1)==(B[k]+u+v>=M)
        checks['addition_carry']+=1

# Multiplication: cells crossing a single boundary bounded by 4N.
for k in range(2,7):
    M=L[k]
    lo=B[k]**2
    hi=(B[k+1]-1)**2
    boundaries=[]
    m=2
    while B[m]<=hi:
      if B[m]>lo: boundaries.append(B[m])
      m+=1
    for t in range(1,min(k,3)):
      W=L[k-t]
      N=M//W
      assert N*W==M
      cells={b:0 for b in boundaries}
      for a in range(N):
        xlo=B[k]+a*W
        xhi=xlo+W-1
        for bidx in range(N):
          ylo=B[k]+bidx*W
          yhi=ylo+W-1
          for bound in boundaries:
            if xlo*ylo<bound<=xhi*yhi:
              cells[bound]+=1
      for bound,cnt in cells.items():
        assert cnt<=4*N,(k,t,bound,cnt,N)
        checks['mul_cell_bounds']+=1

res={'status':'PASS','checks':dict(checks),'sub_examples':examples}
from pathlib import Path
with open(Path(__file__).with_name('v628_theorem_checks.json'),'w') as f:
    json.dump(res,f,indent=2)
print(json.dumps(res,indent=2))
