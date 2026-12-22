"""Cycle LP reduced by symmetry (letter permutations and reversal), with an exact rational certificate.
min sum y_e  s.t.  y(c) >= ceil(|c|/w) for every closed walk c (length <= P) in the graph of n-mers, n=w+k.
usage: w k s seconds [P]"""
import sys,math,time,json,os,itertools
from fractions import Fraction
import numpy as np, numba as nb
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from fwdcp import necklaces,cyc_edges
from bounds import g_count,old_bound,new_bound
from cyclp import walks
def orbits(n,s):
    E=s**n; e=np.arange(E); d=np.stack([(e//s**(n-1-i))%s for i in range(n)]); pw=np.array([s**(n-1-i) for i in range(n)])
    rep=e.copy()
    for p in itertools.permutations(range(s)):
        q=np.array(p)[d]; rep=np.minimum(rep,np.minimum(pw@q,pw@q[::-1]))
    # rep is the min over the full group, since group elements are all (perm, rev)
    u,inv,cnt=np.unique(rep,return_inverse=True,return_counts=True); return inv,cnt
@nb.njit(parallel=True,cache=True)
def sep(y,M,s,P,srcs,need,eps):
    """for each source and length: violated closed walk, as edge lists"""
    S=len(srcs); out=np.full((S,P+1,P),-1,np.int32)
    for i in nb.prange(S):
        d,pr=walks(y,M,s,P,srcs[i])
        for p in range(1,P+1):
            if d[p,srcs[i]]<need[p]-eps:
                v=srcs[i]
                for q in range(p,0,-1):
                    u=pr[q,v]; out[i,p,q-1]=u*s+v%s; v=u
    return out
def run(w,k,s,tl,P=None,verbose=False,eps=1e-6):
    t0=time.time(); n=w+k; M=s**(n-1); E=M*s; P=P or 3*w+1
    inv,cnt=orbits(n,s); V=len(cnt); invM,_=orbits(n-1,s); _,srcs=np.unique(invM,return_index=True); srcs=srcs.astype(np.int64)
    need=np.array([0]+[math.ceil(p/w) for p in range(1,P+1)],float)
    rows=[];rhs=[];seen=set();ex={}
    def addc(es,b):
        r=tuple(sorted(int(inv[e]) for e in es))
        if r in seen: return 0
        seen.add(r); ex[r]=[int(e) for e in es]; u,c=np.unique(r,return_counts=True); rows.append((u,c)); rhs.append(b); return 1
    for d in range(1,min(n+1,14)+1):
        for c in necklaces(d,s): addc(cyc_edges(c,n,s),math.ceil(d/w))
    it=0;conv=False;best=None
    while True:
        I=np.concatenate([np.full(len(u),i) for i,(u,c) in enumerate(rows)]); J=np.concatenate([u for u,c in rows]); C=np.concatenate([c for u,c in rows]).astype(float)
        A=csr_matrix((C,(I,J)),shape=(len(rows),V))
        R=linprog(cnt.astype(float),A_ub=-A,b_ub=-np.array(rhs,float),bounds=(0,None),method='highs')
        lam=np.maximum(-R.ineqlin.marginals,0); y=np.maximum(R.x,0)[inv]; it+=1
        best=(R.fun,[(rows[i],rhs[i],lam[i]) for i in np.nonzero(lam>1e-9)[0]])
        if time.time()-t0>tl: break
        out=sep(y,M,s,P,srcs,need,eps); new=0
        for i,p in np.argwhere(out[:,:,0]>=0): new+=addc(out[i,p,:p],int(need[p]))
        if verbose: print(f'   it {it} val {R.fun:.4f} rows {len(rows)} new {new} {time.time()-t0:.0f}s',flush=True)
        if not new: conv=True; break
        # drop long-slack rows to keep the LP small
        if len(rows)>12000:
            sl=A@R.x-np.array(rhs[:A.shape[0]]); keep=[i for i in range(len(rows)) if i>=A.shape[0] or sl[i]<0.3]
            rows=[rows[i] for i in keep]; rhs=[rhs[i] for i in keep]
    # exact certificate: rational multipliers, scaled so that no n-mer is used more than once in total
    val,D=best; load=[Fraction(0)]*V; tot=Fraction(0); L=[]; cw=[]
    for (u,c),b,l in D:
        q=Fraction(int(l*10**9),10**9)
        if q<=0: continue
        L.append((u,c,b,q)); cw.append((ex[tuple(int(z) for z in np.repeat(u,c))],int(l*10**9))); tot+=q*b
        for a,m in zip(u,c): load[a]+=q*int(m)
    f=max((load[a]/int(cnt[a]) for a in range(V)),default=Fraction(1)); f=max(f,Fraction(1)); cert=tot/f
    h={}
    for u,c,b,q in L: h[int(c.sum())]=h.get(int(c.sum()),0)+float(q)
    return dict(lp=val,conv=conv,lower=math.ceil(cert),cert=cert,it=it,rows=len(rows),lengths={a:round(b,2) for a,b in sorted(h.items())},time=time.time()-t0,y=y,walks=cw)
if __name__=='__main__':
    w,k,s,tl=map(int,sys.argv[1:5]); P=int(sys.argv[5]) if len(sys.argv)>5 else None
    nb.set_num_threads(int(os.environ.get('NT','1')))
    r=run(w,k,s,tl,P,verbose=bool(os.environ.get('VB')))
    print((w,k,s),'LP',round(r['lp'],4),'certified lower',r['lower'],'converged' if r['conv'] else 'stopped','| g',g_count(w,k,s),'old',old_bound(w,k,s),'chain',new_bound(w,k,s),'|',r['lengths'],round(r['time'],1),'s',flush=True)
    json.dump(dict(w=w,k=k,s=s,lp=r['lp'],lower=r['lower'],conv=r['conv'],walks=r['walks']),open(os.path.dirname(os.path.abspath(__file__))+f'/../.cache/cert-lp-w{w}-k{k}-s{s}.json','w'))
