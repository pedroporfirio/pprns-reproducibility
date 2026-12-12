from __future__ import annotations
from dataclasses import dataclass
from math import prod
from bisect import bisect_right
from typing import Iterable, Sequence, Tuple


def first_primes(n: int) -> list[int]:
    if n < 1:
        return []
    ps=[]; x=2
    while len(ps)<n:
        ok=True
        d=2
        while d*d<=x:
            if x%d==0:
                ok=False; break
            d += 1 if d==2 else 2
        if ok: ps.append(x)
        x += 1
    return ps


def egcd(a:int,b:int):
    if b==0: return a,1,0
    g,x,y=egcd(b,a%b)
    return g,y,x-(a//b)*y


def inv_mod(a:int,m:int)->int:
    g,x,_=egcd(a%m,m)
    if g!=1: raise ValueError(f'{a} has no inverse mod {m}')
    return x%m


class PPRNSContext:
    def __init__(self, nprimes:int=64):
        self.primes=first_primes(nprimes)
        self.L=[1]  # L[0]=1
        for p in self.primes:
            self.L.append(self.L[-1]*p)
        self.B=[None,0]  # B[1]=0
        for k in range(2,nprimes+1):
            self.B.append(self.B[-1]+self.L[k-1])
        self.ends=[None]+[self.B[k]+self.L[k]-1 for k in range(1,nprimes+1)]

    def level(self,x:int)->int:
        if x<0: raise ValueError('magnitude must be nonnegative')
        # blocks are contiguous: B[k]..B[k+1)-1, except final known level
        # find largest B <= x
        lo,hi=1,len(self.primes)
        while lo<=hi:
            mid=(lo+hi)//2
            if self.B[mid] <= x: lo=mid+1
            else: hi=mid-1
        k=hi
        if k<1 or x>self.ends[k]:
            raise ValueError('Need more primes')
        return k

    def start_pattern(self,k:int)->Tuple[int,...]:
        b=self.B[k]
        return tuple(b%p for p in self.primes[:k])

    def end_pattern(self,k:int)->Tuple[int,...]:
        e=self.ends[k]
        return tuple(e%p for p in self.primes[:k])

CTX=PPRNSContext(80)

@dataclass(frozen=True)
class PPRNSMag:
    level:int
    residues:Tuple[int,...]

@dataclass(frozen=True)
class SignedPPRNS:
    negative:bool
    mag:PPRNSMag

@dataclass(frozen=True)
class BEXPrepared:
    M:int
    bs:Tuple[int,...]
    h:int


def validate_mag(a:PPRNSMag,ctx:PPRNSContext=CTX):
    if not 1<=a.level<=len(ctx.primes): raise ValueError('invalid level')
    if len(a.residues)!=a.level: raise ValueError('wrong residue count')
    for r,p in zip(a.residues,ctx.primes[:a.level]):
        if not 0<=r<p: raise ValueError('invalid residue')


def encode_mag(x:int,ctx:PPRNSContext=CTX)->PPRNSMag:
    k=ctx.level(x)
    return PPRNSMag(k,tuple(x%p for p in ctx.primes[:k]))


def crt_pairwise(residues:Sequence[int],mods:Sequence[int])->int:
    M=prod(mods); s=0
    for r,m in zip(residues,mods):
        Mi=M//m
        s += (r%m)*inv_mod(Mi,m)*Mi
    return s%M


def decode_mag(a:PPRNSMag,ctx:PPRNSContext=CTX)->int:
    validate_mag(a,ctx); k=a.level; b=ctx.B[k]
    dres=[(r-b%p)%p for r,p in zip(a.residues,ctx.primes[:k])]
    d=crt_pairwise(dres,ctx.primes[:k])
    return b+d


def is_zero_mag(a:PPRNSMag)->bool:
    return a.level==1 and a.residues==(0,)


def encode_signed(x:int,ctx:PPRNSContext=CTX)->SignedPPRNS:
    m=encode_mag(abs(x),ctx)
    return SignedPPRNS(x<0 and not is_zero_mag(m),m)


def decode_signed(a:SignedPPRNS,ctx:PPRNSContext=CTX)->int:
    x=decode_mag(a.mag,ctx)
    return -x if a.negative else x


def normalize_signed(neg:bool,m:PPRNSMag)->SignedPPRNS:
    return SignedPPRNS(False if is_zero_mag(m) else neg,m)


def inc_mag(a:PPRNSMag,ctx:PPRNSContext=CTX)->PPRNSMag:
    validate_mag(a,ctx); k=a.level
    rs=tuple((r+1)%p for r,p in zip(a.residues,ctx.primes[:k]))
    if a.residues!=ctx.end_pattern(k): return PPRNSMag(k,rs)
    if k==len(ctx.primes): raise ValueError('Need one more prime')
    p=ctx.primes[k]
    return PPRNSMag(k+1,rs+(ctx.B[k+1]%p,))


def dec_mag(a:PPRNSMag,ctx:PPRNSContext=CTX)->PPRNSMag:
    validate_mag(a,ctx); k=a.level
    if is_zero_mag(a): raise ValueError('zero has no nonnegative predecessor')
    rs=tuple((r-1)%p for r,p in zip(a.residues,ctx.primes[:k]))
    if a.residues!=ctx.start_pattern(k): return PPRNSMag(k,rs)
    return PPRNSMag(k-1,rs[:-1])


def mixed_radix_digits_of_offset(d:int,ctx:PPRNSContext,k:int)->list[int]:
    if not 0<=d<ctx.L[k]: raise ValueError('offset outside block')
    q=[]
    for p in ctx.primes[:k]:
        q.append(d%p); d//=p
    return q


def mixed_radix_digits(a:PPRNSMag,ctx:PPRNSContext=CTX)->list[int]:
    return mixed_radix_digits_of_offset(decode_mag(a,ctx)-ctx.B[a.level],ctx,a.level)


def cmp_mag(a:PPRNSMag,b:PPRNSMag,ctx:PPRNSContext=CTX)->int:
    if a.level!=b.level: return -1 if a.level<b.level else 1
    qa=mixed_radix_digits(a,ctx); qb=mixed_radix_digits(b,ctx)
    for x,y in zip(reversed(qa),reversed(qb)):
        if x!=y: return -1 if x<y else 1
    return 0


def bex_prepare(a:PPRNSMag,ctx:PPRNSContext=CTX)->BEXPrepared:
    validate_mag(a,ctx); k=a.level; M=ctx.L[k]; b0=ctx.B[k]
    bs=[]; numerator=0
    for r,p in zip(a.residues,ctx.primes[:k]):
        di=(r-b0%p)%p
        Mi=M//p; ui=inv_mod(Mi,p)
        bi=(di*ui)%p
        bs.append(bi); numerator += bi*Mi
    h,rem=divmod(numerator,M)
    # exact identity check against decoded relative offset
    if rem!=decode_mag(a,ctx)-b0: raise AssertionError('BEX identity failed')
    return BEXPrepared(M,tuple(bs),h)


def mod_query(a:PPRNSMag,q:int,ctx:PPRNSContext=CTX,prep:BEXPrepared|None=None)->int:
    if q<=0: raise ValueError('q must be positive')
    if prep is None: prep=bex_prepare(a,ctx)
    k=a.level; acc=0
    for bi,p in zip(prep.bs,ctx.primes[:k]):
        acc += bi*((prep.M//p)%q)
    d=(acc-prep.h*(prep.M%q))%q
    return (ctx.B[k]%q+d)%q


def add_mag(a:PPRNSMag,b:PPRNSMag,ctx:PPRNSContext=CTX)->PPRNSMag:
    # reference scale determination; residue production is local/BEX
    m=ctx.level(decode_mag(a,ctx)+decode_mag(b,ctx))
    pa,pb=bex_prepare(a,ctx),bex_prepare(b,ctx)
    out=[]
    for j,p in enumerate(ctx.primes[:m]):
        ar=a.residues[j] if j<a.level else mod_query(a,p,ctx,pa)
        br=b.residues[j] if j<b.level else mod_query(b,p,ctx,pb)
        out.append((ar+br)%p)
    return PPRNSMag(m,tuple(out))


def sub_mag(a:PPRNSMag,b:PPRNSMag,ctx:PPRNSContext=CTX)->PPRNSMag:
    if cmp_mag(a,b,ctx)<0: raise ValueError('requires a>=b')
    m=ctx.level(decode_mag(a,ctx)-decode_mag(b,ctx))
    pa,pb=bex_prepare(a,ctx),bex_prepare(b,ctx)
    out=[]
    for j,p in enumerate(ctx.primes[:m]):
        ar=a.residues[j] if j<a.level else mod_query(a,p,ctx,pa)
        br=b.residues[j] if j<b.level else mod_query(b,p,ctx,pb)
        out.append((ar-br)%p)
    return PPRNSMag(m,tuple(out))


def product_level_from_values(x:int,y:int,ctx:PPRNSContext=CTX)->tuple[int,int]:
    kx,ky=ctx.level(x),ctx.level(y)
    dx,dy=x-ctx.B[kx],y-ctx.B[ky]
    qx=mixed_radix_digits_of_offset(dx,ctx,kx)
    qy=mixed_radix_digits_of_offset(dy,ctx,ky)
    for t in range(1,max(kx,ky)+1):
        tx=min(t,kx); ty=min(t,ky)
        lowx=ctx.B[kx]+sum(qx[i]*ctx.L[i] for i in range(kx-tx,kx))
        highx=lowx+ctx.L[kx-tx]-1
        lowy=ctx.B[ky]+sum(qy[i]*ctx.L[i] for i in range(ky-ty,ky))
        highy=lowy+ctx.L[ky-ty]-1
        ml,mh=ctx.level(lowx*lowy),ctx.level(highx*highy)
        if ml==mh: return ml,t
    return ctx.level(x*y),max(kx,ky)


def mul_mag(a:PPRNSMag,b:PPRNSMag,ctx:PPRNSContext=CTX)->PPRNSMag:
    x,y=decode_mag(a,ctx),decode_mag(b,ctx)
    m,_=product_level_from_values(x,y,ctx)
    pa,pb=bex_prepare(a,ctx),bex_prepare(b,ctx)
    out=[]
    for j,p in enumerate(ctx.primes[:m]):
        ar=a.residues[j] if j<a.level else mod_query(a,p,ctx,pa)
        br=b.residues[j] if j<b.level else mod_query(b,p,ctx,pb)
        out.append((ar*br)%p)
    return PPRNSMag(m,tuple(out))


def neg_signed(a:SignedPPRNS,ctx:PPRNSContext=CTX)->SignedPPRNS:
    return normalize_signed(not a.negative,a.mag)


def cmp_signed(a:SignedPPRNS,b:SignedPPRNS,ctx:PPRNSContext=CTX)->int:
    if a.negative!=b.negative: return -1 if a.negative else 1
    c=cmp_mag(a.mag,b.mag,ctx)
    return -c if a.negative else c


def add_signed(a:SignedPPRNS,b:SignedPPRNS,ctx:PPRNSContext=CTX)->SignedPPRNS:
    if a.negative==b.negative:
        return normalize_signed(a.negative,add_mag(a.mag,b.mag,ctx))
    c=cmp_mag(a.mag,b.mag,ctx)
    if c==0: return encode_signed(0,ctx)
    if c>0: return normalize_signed(a.negative,sub_mag(a.mag,b.mag,ctx))
    return normalize_signed(b.negative,sub_mag(b.mag,a.mag,ctx))


def sub_signed(a:SignedPPRNS,b:SignedPPRNS,ctx:PPRNSContext=CTX)->SignedPPRNS:
    return add_signed(a,neg_signed(b,ctx),ctx)


def mul_signed(a:SignedPPRNS,b:SignedPPRNS,ctx:PPRNSContext=CTX)->SignedPPRNS:
    return normalize_signed(a.negative^b.negative,mul_mag(a.mag,b.mag,ctx))


def inc_signed(a:SignedPPRNS,ctx:PPRNSContext=CTX)->SignedPPRNS:
    if not a.negative: return SignedPPRNS(False,inc_mag(a.mag,ctx))
    if decode_mag(a.mag,ctx)==1: return encode_signed(0,ctx)
    return SignedPPRNS(True,dec_mag(a.mag,ctx))


def dec_signed(a:SignedPPRNS,ctx:PPRNSContext=CTX)->SignedPPRNS:
    if a.negative: return SignedPPRNS(True,inc_mag(a.mag,ctx))
    if is_zero_mag(a.mag): return encode_signed(-1,ctx)
    return SignedPPRNS(False,dec_mag(a.mag,ctx))


def divmod2_mag(a:PPRNSMag,ctx:PPRNSContext=CTX)->tuple[PPRNSMag,int]:
    x=decode_mag(a,ctx); qv,r=divmod(x,2); m=ctx.level(qv)
    prep=bex_prepare(a,ctx); x4=mod_query(a,4,ctx,prep); q2=x4//2
    out=[]
    for j,p in enumerate(ctx.primes[:m]):
        if p==2: out.append(q2)
        else:
            xi=a.residues[j] if j<a.level else mod_query(a,p,ctx,prep)
            out.append(((xi-r)*inv_mod(2,p))%p)
    return PPRNSMag(m,tuple(out)),r


def divmod2_signed(a:SignedPPRNS,ctx:PPRNSContext=CTX)->tuple[SignedPPRNS,int]:
    qmag,rmag=divmod2_mag(a.mag,ctx)
    q=normalize_signed(a.negative,qmag)
    return q,(-rmag if a.negative else rmag)
