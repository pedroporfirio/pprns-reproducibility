#!/usr/bin/env python3
"""PPRNS v6.33. Signed ADD/SUB exact end-to-end (from canonical words to
canonical words), with four implementations. Preprocessing timed separately.

All scale decisions in 'dyadic' variants use exact certified interval
inequalities. Their fallback can materialize a full-width numerator.
Not a parallel RNS hardware simulation. No speed superiority claimed.
"""
from __future__ import annotations
from dataclasses import dataclass
import argparse, bisect, csv, json, math, random, statistics, time, zlib
from pathlib import Path

OUTPUT=Path(__file__).resolve().parent


def primes(n):
    ans=[];v=2
    while len(ans)<n:
        if all(v%p for p in ans if p*p<=v):ans.append(v)
        v+=1
    return ans


def ceildiv(a,b):return -(-a//b)

@dataclass(frozen=True)
class Word:
    level:int
    digits:tuple[int,...]
    negative:bool=False

class Context:
    def __init__(self,kmax):
        self.kmax=kmax
        self.ps=[0]+primes(kmax+2)
        self.L=[1]
        for i in range(1,kmax+3):self.L.append(self.L[-1]*self.ps[i])
        self.B=[None,0]
        for i in range(2,kmax+3):self.B.append(self.B[-1]+self.L[i-1])
        self.pcache={};self.extension={};self.threshold={};self.ratio={};self.precisions={}
    def level(self,x):
        if x<0:raise ValueError('negative magnitude')
        i=bisect.bisect_right(self.B[1:],x)
        if i>self.kmax+1: raise ValueError('range missing')
        return i
    def encode(self,x):
        k=self.level(abs(x))
        return Word(k,tuple(abs(x)%p for p in self.ps[1:k+1]),x<0)
    def const(self,k):
        if k not in self.pcache:
            ps=self.ps[1:k+1];M=self.L[k];B=self.B[k]
            Mi=tuple(M//p for p in ps)
            inv=tuple(pow(t,-1,p) for t,p in zip(Mi,ps))
            self.pcache[k]={'ps':ps,'M':M,'B':B,'Mi':Mi,'inv':inv,'bmod':tuple(B%p for p in ps),
                            'future':self.ps[k+1], 'M_inv_future':pow(M,-1,self.ps[k+1]),
                            'future_mi':tuple(t%self.ps[k+1] for t in Mi)}
        return self.pcache[k]
    def prepare_extension(self,k,j):
        key=(k,j)
        if key not in self.extension:
            c=self.const(k);p=self.ps[j]
            self.extension[key]=(tuple(Mi%p for Mi in c['Mi']),c['M']%p,c['B']%p)
        return self.extension[key]
    def precompute_for_shapes(self, shapes):
        start=time.perf_counter_ns()
        for k,l in shapes:
            self.const(k);self.const(l)
            # precompute all possible operand query modules for local-first output.
            for j in range(k+2):
                if j>k and j<=self.kmax+1:self.prepare_extension(k,j)
                if j>l and j<=self.kmax+1:self.prepare_extension(l,j)
            # exact normalized constants for all possible SUB boundaries and ADD threshold
            maxF=1
            while maxF<=self.L[k].bit_length()+2:maxF*=2
            Fs=[];F=4
            while F<=maxF*2:Fs.append(F);F*=2
            self.precisions[(k,l)]=Fs
            for F in Fs:
                Q=1<<F
                ratio_floor=self.L[l]*Q//self.L[k]
                self.ratio[(k,l,F)]=(ratio_floor,ratio_floor+int(self.L[l]*Q%self.L[k]!=0))
                for j in range(2,k+2):
                    N=self.B[j]-self.B[k]+self.B[l]
                    for op in ('-','+'):
                        val=N if op=='-' else N-2*self.B[l]
                        u=val*Q
                        q=u//self.L[k]
                        self.threshold[(k,l,j,op,F)]=(q,q+int(u%self.L[k]!=0),val)
        return (time.perf_counter_ns()-start)/1e6

    def alpha(self,w):
        c=self.const(w.level)
        return tuple(((r-b)%p*inv)%p for r,b,p,inv in zip(w.digits,c['bmod'],c['ps'],c['inv']))

    def from_alpha(self,k,alpha):
        c=self.const(k);S=sum(a*m for a,m in zip(alpha,c['Mi']));rank,u=divmod(S,c['M'])
        assert 0<=rank<k
        return c['B']+u,rank

    def modquery(self,prep,j):
        w,alpha,rank=prep
        if j<=w.level:return w.digits[j-1]
        mods,Mmod,Bmod=self.prepare_extension(w.level,j)
        return (sum(a*m for a,m in zip(alpha,mods))-rank*Mmod+Bmod)%self.ps[j]

    def shadow_rank(self,w,alpha,shadow):
        c=self.const(w.level);r=c['future']; dr=(shadow-c['B'])%r
        rank=(sum(a*m for a,m in zip(alpha,c['future_mi']))-dr)*c['M_inv_future']%r
        assert 0<=rank<w.level, ('invalid shadow',rank,w.level)
        return rank


class Eval:
    def __init__(self,ctx,method):
        self.ctx=ctx;self.method=method
        self.count={'scale_questions':0,'missing_channels':0,'bex_contributions':0,'wide_mod_lifts':0,'lattice_calls':0,
                    'precision_rounds':0,'Fmax':0,'offset_crt_reconstructions':0,
                    'boundary_tests':0,'same_length_comparisons':0}
        self.prepared={}; self.shadows={}

    def init(self, words, valid_shadows=None):
        self.prepared={};self.shadows={}
        if valid_shadows:
            self.shadows={id(w):s for w,s in zip(words,valid_shadows)}

    def prep(self,w):
        key=id(w)
        if key not in self.prepared:
            al=self.ctx.alpha(w)
            if self.method in ('wide','local','hybrid'):
                value,rank=self.ctx.from_alpha(w.level,al)
                self.count['offset_crt_reconstructions']+=1
            elif self.method=='shadow':
                rank=self.ctx.shadow_rank(w,al,self.shadows[id(w)])
                value=None
            else:
                rank=None;value=None
            self.prepared[key]={'w':w,'al':al,'rank':rank,'value':value}
        return self.prepared[key]

    def native_mag(self,w):
        p=self.prep(w)
        if p['value'] is None:
            val,rank=self.ctx.from_alpha(w.level,p['al'])
            self.count['offset_crt_reconstructions']+=1
            p['value']=val
            if p['rank'] is None:p['rank']=rank
        return p['value']

    def _bound(self,p,F):
        k=p['w'].level;c=self.ctx.const(k)
        Q=1<<F
        S=sum((a<<F)//mod for a,mod in zip(p['al'],c['ps']))
        if p['rank'] is None and S//Q==(S+k-1)//Q:
            p['rank']=S//Q
        if p['rank'] is None:return None
        lo=max(0,S-p['rank']*Q)
        hi=min(Q,S-p['rank']*Q+k) # exact theta is in [0,1)
        assert 0<=lo<=hi<=Q,(F,k,p['rank'],lo,hi)
        return lo,hi

    def cert(self,A,B,op,j):
        """For A level k >= B level l, certifies dA +/- dB >= N_j,
        where N_j = B_j - B_k - B_l (ADD), or +B_l (SUB),
        with exact dyadic interval certificates.
        op '+' for ADD, '-' for ordered subtraction.
        """
        k=A.level;l=B.level;assert k>=l
        self.count['scale_questions']+=1
        pA=self.prep(A);pB=self.prep(B);ctx=self.ctx
        # Exact-wide version goes through directly-decoded operands
        if self.method in ('wide','local','hybrid'):
            x=pA['value'];y=pB['value'];N=ctx.B[j]-ctx.B[k]+(-ctx.B[l] if op=='+' else ctx.B[l])
            return (x-ctx.B[k])+(y-ctx.B[l] if op=='+' else -(y-ctx.B[l]))>=N
        for F in ctx.precisions[(k,l)]:
            self.count['precision_rounds']+=1
            self.count['Fmax']=max(F,self.count['Fmax'])
            ba=self._bound(pA,F);bb=self._bound(pB,F)
            if ba is None or bb is None:continue
            Q=1<<F
            tau_lo,tau_hi=ctx.ratio[(k,l,F)]
            b_lo=(bb[0]*tau_lo)//Q
            b_hi=ceildiv(bb[1]*tau_hi,Q)
            if op=='+':lo,hi=ba[0]+b_lo,ba[1]+b_hi
            else:lo,hi=ba[0]-b_hi,ba[1]-b_lo
            tlo,thi,N=ctx.threshold[(k,l,j,op,F)]
            if lo>=thi:return True
            if hi<tlo:return False
            # E = (dA +/- dB)/L_k belongs to (1/L_k) Z
            if (hi-lo)*ctx.L[k]<Q:
                self.count['lattice_calls']+=1
                numerator=ceildiv(ctx.L[k]*lo,Q)
                # verify n agrees with truth once in tests, but no direct values here
                return numerator>=N
        raise AssertionError(f'dyadic cutoff inadequate for shape {(k,l)}')

    def ordered(self,A,B):
        """Return the pair in nonincreasing magnitude order and signed result orientation."""
        if A.level!=B.level:return (A,B,1) if A.level>B.level else (B,A,-1)
        if A.digits==B.digits:return A,B,0
        self.count['same_length_comparisons']+=1
        if self.method in ('wide','local','hybrid'):
            xa=self.native_mag(A);xb=self.native_mag(B)
            sign=(xa>xb)-(xa<xb)
        else:
            # Compare offsets at a zero threshold by reusing a special predicate.
            sign=1 if self.cert_zero(A,B) else -1
        return (A,B,1) if sign>0 else (B,A,-1)

    def cert_zero(self,A,B):
        """A level k=B level k.  Determine d_A>=d_B, equality ruled out."""
        assert A.level==B.level
        k=A.level;ctx=self.ctx
        self.count['scale_questions']+=1
        pA=self.prep(A);pB=self.prep(B)
        for F in ctx.precisions[(k,k)]:
            self.count['precision_rounds']+=1
            self.count['Fmax']=max(F,self.count['Fmax'])
            ba=self._bound(pA,F);bb=self._bound(pB,F)
            if ba is None or bb is None:continue
            Q=1<<F;lo=ba[0]-bb[1];hi=ba[1]-bb[0]
            if lo>=0:return True
            if hi<0:return False
            if (hi-lo)*ctx.L[k]<Q:
                self.count['lattice_calls']+=1
                return ceildiv(ctx.L[k]*lo,Q)>=0
        raise AssertionError('lack of enough precision')

    def locate_sub(self,A,B):
        k=A.level;l=B.level
        if A.digits==B.digits and k==l:return 1
        if self.method in ('wide','local','hybrid'):
            return self.ctx.level(self.native_mag(A)-self.native_mag(B))
        # k>=l+2 => result in {k-1,k}: one required threshold
        if k>=l+2:
            self.count['boundary_tests']+=1
            return k if self.cert(A,B,'-',k) else k-1
        # Otherwise a top-down direct boundary search
        for j in range(k,1,-1):
            self.count['boundary_tests']+=1
            if self.cert(A,B,'-',j):return j
        return 1

    def mag_add(self,A,B):
        if A.level<B.level:A,B=B,A
        k=A.level;l=B.level
        m=self.ctx.level(self.native_mag(A)+self.native_mag(B)) if self.method in ('wide','local','hybrid') else k+int(self.cert(A,B,'+',k+1))
        return self.materialize(A,B,m,'+')

    def mag_sub(self,A,B):
        if A.level<B.level:raise AssertionError('ordered subtraction expected')
        m=self.locate_sub(A,B)
        return self.materialize(A,B,m,'-')

    def materialize(self,A,B,m,op):
        prA=self.prep(A);prB=self.prep(B)
        ctx=self.ctx
        out=[]
        for j in range(1,m+1):
            if j<=A.level:ra=A.digits[j-1]
            else:
                self.count['missing_channels']+=1
                if self.method=='hybrid':
                    self.count['wide_mod_lifts']+=1
                    ra=prA['value']%ctx.ps[j]
                else:
                    self.count['bex_contributions']+=A.level
                    ra=ctx.modquery((A,prA['al'],prA['rank']),j)
            if j<=B.level:rb=B.digits[j-1]
            else:
                self.count['missing_channels']+=1
                if self.method=='hybrid':
                    self.count['wide_mod_lifts']+=1
                    rb=prB['value']%ctx.ps[j]
                else:
                    self.count['bex_contributions']+=B.level
                    rb=ctx.modquery((B,prB['al'],prB['rank']),j)
            out.append((ra+rb if op=='+' else ra-rb)%ctx.ps[j])
        return m,tuple(out)

    def signed(self,A,B,operation):
        if self.method=='wide':
            xa=self.native_mag(A);xb=self.native_mag(B)
            sa=-xa if A.negative else xa
            sb=-xb if B.negative else xb
            z=sa+sb if operation=='ADD' else sa-sb
            m=self.ctx.level(abs(z))
            return Word(m,tuple(abs(z)%p for p in self.ctx.ps[1:m+1]),z<0)
        # SUB(A,B) == ADD(A,-B), with sign-magnitude canonical input.
        bb_negative=B.negative ^ (operation=='SUB')
        if A.negative==bb_negative:
            m,rr=self.mag_add(A,B)
            return Word(m,rr,A.negative and not(m==1 and rr==(0,)))
        big,small,orientation=self.ordered(A,B)
        if orientation==0:return Word(1,(0,),False)
        m,rr=self.mag_sub(big,small)
        sign=A.negative if orientation>0 else bb_negative
        return Word(m,rr,sign and not(m==1 and rr==(0,)))


def prepare_samples(ctx,shape,n,seed):
    k,l,kind=shape
    rng=random.Random(seed+zlib.crc32(repr(shape).encode())%999983)
    out=[]
    for _ in range(n):
        x=ctx.B[k]+rng.randrange(ctx.L[k]); y=ctx.B[l]+rng.randrange(ctx.L[l]);
        if kind=='ADD_same':op='ADD';sx=x;sy=y
        elif kind=='ADD_gap':op='ADD';sx=x;sy=y
        elif kind=='SUB_same':op='SUB';sx=x;sy=y
        elif kind=='SUB_gap':op='SUB';sx=x;sy=y
        elif kind=='ADD_cancel':op='ADD';sx=x;sy=-y
        elif kind=='SUB_neg':op='SUB';sx=-x;sy=-y
        else:raise ValueError(kind)
        A=ctx.encode(sx);B=ctx.encode(sy)
        Sh=(abs(sx)%ctx.ps[A.level+1],abs(sy)%ctx.ps[B.level+1])
        expected=sx+sy if op=='ADD' else sx-sy
        out.append((A,B,Sh,op,expected))
    return out


def run_batch(ctx, method, rows, expected=True):
    results=[];cnts=[]
    for A,B,sh,op,truth in rows:
        E=Eval(ctx,method);E.init((A,B),sh)
        out=E.signed(A,B,op)
        results.append(out);cnts.append(E.count)
        if expected:
            exp=ctx.encode(truth)
            assert out==exp, (method,op,A,B,out,exp,truth,E.count)
            if method!='wide':
                actual_second_sign=B.negative ^ (op=='SUB')
                if A.negative==actual_second_sign:
                    k=max(A.level,B.level);l=min(A.level,B.level)
                    q=(out.level-k)+(out.level-l)
                elif A.level==B.level and A.digits==B.digits:
                    q=0  # zero shortcut
                else:
                    q=max(0,out.level-min(A.level,B.level))
                assert E.count['missing_channels']==q,(method,op,A,B,out.level,E.count,q)
    return results,cnts


def test_exhaustive():
    ctx=Context(10)
    ctx.precompute_for_shapes((k,l) for k in range(1,6) for l in range(1,k+1))
    # Covers sign changes, equalities, adjacent and distant level differences.
    for x in range(-35,36):
        for y in range(-35,36):
            a,b=ctx.encode(x),ctx.encode(y)
            s=(abs(x)%ctx.ps[a.level+1],abs(y)%ctx.ps[b.level+1])
            for op in ('ADD','SUB'):
                want=ctx.encode(x+y if op=='ADD' else x-y)
                for method in ('wide','local','hybrid','dyadic','shadow'):
                    E=Eval(ctx,method);E.init((a,b),s)
                    got=E.signed(a,b,op)
                    assert got==want,(x,y,op,method,got,want)
    return (71*71*2*5)


def special_boundaries(ctx):
    ctx.precompute_for_shapes((k,k) for k in (3,5,7,10,20,40,80,128) if k<ctx.kmax)
    checked=0
    for k in (3,5,7,10,20,40,80,128):
        if k>=ctx.kmax:continue
        B=ctx.B[k];M=ctx.L[k];T=M-B
        # +x +y = B_{k+1} exactly and +/- 1.
        pairs=[(0,T), (0,T-1),(1,T),(T//2,T-T//2), (T//2,T-T//2+1)]
        for dx,dy in pairs:
            if not(0<=dx<M and 0<=dy<M):continue
            x=B+dx;y=B+dy
            for signa,signb in ((1,1),(1,-1),(-1,1),(-1,-1)):
                a=ctx.encode(signa*x);b=ctx.encode(signb*y)
                shadows=(abs(x)%ctx.ps[k+1],abs(y)%ctx.ps[k+1])
                for op in ('ADD','SUB'):
                    expect=ctx.encode(signa*x+signb*y if op=='ADD' else signa*x-signb*y)
                    for method in ('wide','local','hybrid','dyadic','shadow'):
                        e=Eval(ctx,method);e.init((a,b),shadows)
                        assert e.signed(a,b,op)==expect,(k,dx,dy,op,method)
                        checked+=1
    return checked


def exact_subboundaries(ctx):
    checked=0
    for k in (6,10,20,40,80,128):
        ctx.precompute_for_shapes([(k,k)])
        for j in sorted(set([2,3,max(3,k//2),k-1,k])):
            if not 2<=j<=k:continue
            target=ctx.B[j]
            for delta in (-1,0,+1):
                t=target+delta
                if not 0<=t<ctx.L[k]:continue
                # Same-level sign cancellation with exact or adjacent boundaries.
                x=ctx.B[k]+t;y=ctx.B[k]
                for sx,sy,operation in [(x,y,'SUB'),(x,-y,'ADD'),(-y,-x,'SUB'),(-x,-y,'ADD')]:
                    A,B=ctx.encode(sx),ctx.encode(sy)
                    shadows=(abs(sx)%ctx.ps[A.level+1],abs(sy)%ctx.ps[B.level+1])
                    expect=ctx.encode(sx+sy if operation=='ADD' else sx-sy)
                    for method in ('wide','local','hybrid','dyadic','shadow'):
                        e=Eval(ctx,method);e.init((A,B),shadows)
                        assert e.signed(A,B,operation)==expect,(k,j,delta,operation,method)
                        checked+=1
    return checked

def measurements(ctx,shape,samples,reps,seed):
    rng=random.Random(seed);order=['wide','local','hybrid','dyadic','shadow']
    # Each method sees identical input words. Only output and on-line work timed.
    data={m:[] for m in order};first_counts={};first_results={}
    # Full correctness and channel-count verification outside the timed section.
    for method in order:
        res,cnt=run_batch(ctx,method,samples,expected=True)
        first_counts[method]=cnt;first_results[method]=res
    for rr in range(reps):
        rng.shuffle(order)
        for method in order:
            t=time.perf_counter_ns()
            results,counts=run_batch(ctx,method,samples,expected=False)
            duration=(time.perf_counter_ns()-t)/len(samples)/1000
            data[method].append(duration)
            # Results are consumed and separately validated before timed repetitions.
    rows=[]
    for method in ('wide','local','hybrid','dyadic','shadow'):
        counters=first_counts[method]
        mean=lambda key:statistics.mean(x[key] for x in counters)
        rows.append({'k':shape[0],'l':shape[1],'scenario':shape[2], 'method':method,'n':len(samples),'repeats':reps,
                     'median_us':round(statistics.median(data[method]),3),'min_us':round(min(data[method]),3),
                     'mean_output_length':round(statistics.mean(x.level for x in first_results[method]),3),
                     'mean_missing_operand_channels':round(mean('missing_channels'),3),
                     'mean_BEX_contributions':round(mean('bex_contributions'),3),
                     'mean_wide_mod_lifts':round(mean('wide_mod_lifts'),3),
                     'mean_scale_questions':round(mean('scale_questions'),3),
                     'mean_boundary_tests':round(mean('boundary_tests'),3),
                     'mean_precision_rounds':round(mean('precision_rounds'),3),
                     'lattice_calls':sum(x['lattice_calls'] for x in counters),
                     'mean_full_CRT_reconstructions':round(mean('offset_crt_reconstructions'),3)})
    return rows


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--n',type=int,default=200);ap.add_argument('--repeats',type=int,default=5)
    ap.add_argument('--quick',action='store_true');args=ap.parse_args()
    import os
    if args.quick:args.n=40;args.repeats=2
    ctx=Context(134)
    # Preprocessing across all currently tested shapes; annotate experiment as amortized.
    ks=[10,20,40,80,128]
    shapes=[(k,k,'ADD_same') for k in ks]+[(k,max(2,k//4),'ADD_gap') for k in ks]
    shapes += [(k,k,'SUB_same') for k in ks]+[(k,max(2,k//4),'SUB_gap') for k in ks]
    shapes += [(k,k,'ADD_cancel') for k in ks]+[(k,k,'SUB_neg') for k in ks]
    variants={(k,l) for k,l,_ in shapes}
    setup_ms=ctx.precompute_for_shapes(variants)
    exhaustive=test_exhaustive() # independent ctx needs precompute!
    boundary=special_boundaries(ctx)
    exact_levels=exact_subboundaries(ctx)
    allrows=[]
    for k,l,kind in shapes:
        sample=prepare_samples(ctx,(k,l,kind),args.n,6615)
        rows=measurements(ctx,(k,l,kind),sample,args.repeats,6615)
        allrows.extend(rows)
        print(f'{kind:12s} {k:3d}/{l:3d}',[(r['method'],r['median_us']) for r in rows],flush=True)
    with (OUTPUT/'pprns_v633_add_sub_end_to_end.csv').open('w',newline='') as fh:
        wr=csv.DictWriter(fh,fieldnames=allrows[0].keys());wr.writeheader();wr.writerows(allrows)
    report={'status':'PASS','test_pairs_exhaustive':exhaustive,'boundary_implementations_verified':boundary,'exact_subtraction_boundary_checks':exact_levels,
            'precompute_ms':round(setup_ms,3),'n_samples_per_scenario':args.n,'repeats':args.repeats,
            'comparisons':len(allrows),'scenarios':len(shapes), 'methods':['wide','local','hybrid','dyadic','shadow'],
            'notes':['All methods start from signed canonical PPRNS words and output signed canonical words.',
                     'Future residues for shadow path are provided in the input state: creation/maintenance excluded.',
                     'CRT constants, cross-level modulo matrices and dyadic thresholds are cached: setup measured separately.',
                     'Full-width wide integer decoding in wide/local/hybrid paths is charged online.',
                     'CPython timings, not architecture-independent speed claims.']}
    (OUTPUT/'pprns_v633_validation.json').write_text(json.dumps(report,indent=2)+'\n')
    print('VERIFIED',json.dumps(report,indent=2))

if __name__=='__main__':main()
