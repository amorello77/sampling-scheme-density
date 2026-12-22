"""Cycle-splitting LP restricted to a family of n-cycles (n=w+k). Cycles outside the family stay whole, so the result is a valid bound.
Family: circular words of length n with at most R runs (R=99: everything). Reports the gain over the plain cycle count g.
usage: w k s R seconds [P]"""
import sys,math,time,json,os
import numpy as np, numba as nb
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from fwdcp import necklaces,cyc_edges
from cyclp2 import orbits
@nb.njit(cache=True)
def sep(y,M,s,P,srcs,need,eps,nodes,pred,pe):
    """closed walks through each source inside the subgraph; nodes are indices 0..N-1, pred[v,a] = predecessor index or -1, pe = edge index"""
    N=len(pred); S=len(srcs); out=np.full((S,P+1,P),-1,np.int32); d=np.empty((P+1,N)); pr=np.empty((P+1,N),np.int32)
    for i in range(S):
        src=srcs[i]; d[0]=1e9; d[0,src]=0
        for p in range(1,P+1):
            for v in range(N):
                b=1e9; ba=0
                for a in range(s):
                    u=pred[v,a]
                    if u>=0:
                        x=d[p-1,u]+y[pe[v,a]]
                        if x<b: b=x; ba=a
                d[p,v]=b; pr[p,v]=ba
            if d[p,src]<need[p]-eps:
                v=src
                for q in range(p,0,-1):
                    a=pr[q,v]; out[i,p,q-1]=pe[v,a]; v=pred[v,a]
    return out
def runs(c):
    return max(1,sum(c[i]!=c[i-1] for i in range(len(c))))
def rle(c):
    n=len(c)
    if len(set(c))==1: return f'{c[0]}^{n}'
    best=None
    for i in range(n):
        r=c[i:]+c[:i]
        if r[0]!=r[-1]:
            q=[1]
            for j in range(1,n):
                if r[j]==r[j-1]: q[-1]+=1
                else: q.append(1)
            q=(-r[0],q)
            if best is None or q>best: best=q
    return '.'.join(map(str,best[1]))
def run(w,k,s,fam,tl,P=None,eps=1e-6):
    t0=time.time(); n=w+k; M=s**(n-1); E=M*s; P=P or 3*w+1; inv,cnt=orbits(n,s)
    F=[]; 
    for d in range(1,n+1):
        if n%d==0: F+=[c for c in necklaces(d,s) if fam(tuple(c)*(n//d))]
    own={}
    for i,c in enumerate(F):
        for e in cyc_edges(c,n,s): own[int(e)]=i
    ed=sorted(own); ob=sorted({int(inv[e]) for e in ed}); oi={o:i for i,o in enumerate(ob)}; cn=np.array([sum(1 for _ in ()) for _ in ob])
    lab=np.array([oi[int(inv[e])] for e in ed]); cn=np.bincount(lab,minlength=len(ob)).astype(float)
    nd=sorted({e//s for e in ed}|{e%M for e in ed}); ni={v:i for i,v in enumerate(nd)}
    pred=np.full((len(nd),s),-1,np.int64); pe=np.full((len(nd),s),-1,np.int64)
    for i,e in enumerate(ed): v=ni[e%M]; a=e//M; pred[v,a]=ni[e//s]; pe[v,a]=i
    inm,_=orbits(n-1,s); _,fi=np.unique(np.array([inm[v] for v in nd]),return_index=True); srcs=fi.astype(np.int64)
    need=np.array([0]+[math.ceil(p/w) for p in range(1,P+1)],float); g=sum(math.ceil(len(c)/w) for c in F)
    rows=[];rhs=[];seen={}
    def addc(es,b):
        r=tuple(sorted(int(lab[e]) for e in es))
        if r in seen: return 0
        seen[r]=list(map(int,es)); u,c=np.unique(r,return_counts=True); rows.append((u,c)); rhs.append(b); return 1
    pos={e:i for i,e in enumerate(ed)}
    for c in F: addc([pos[int(e)] for e in cyc_edges(c,n,s)],math.ceil(len(c)/w))
    conv=False;it=0
    while True:
        A=csr_matrix((np.concatenate([c for u,c in rows]).astype(float),(np.repeat(np.arange(len(rows)),[len(u) for u,_ in rows]),np.concatenate([u for u,c in rows]))),shape=(len(rows),len(ob)))
        R=linprog(cn,A_ub=-A,b_ub=-np.array(rhs,float),bounds=(0,None),method='highs'); y=np.maximum(R.x,0)[lab]; it+=1; lam=-R.ineqlin.marginals
        if time.time()-t0>tl: break
        out=sep(y,M,s,P,srcs,need,eps,np.array(nd),pred,pe); new=0
        for i,p in np.argwhere(out[:,:,0]>=0): new+=addc(out[i,p,:p],int(need[p]))
        if not new: conv=True; break
    keys=list(seen); D=[([ed[e] for e in seen[keys[i]]],rhs[i],float(lam[i])) for i in np.nonzero(lam>1e-7)[0]]
    return dict(gain=R.fun-g,g=g,cycles=len(F),edges=len(ed),conv=conv,it=it,D=D,time=time.time()-t0,F=F)
def defects(c):
    "positions where the word breaks period 2"
    return sum(c[i]!=c[i-2] for i in range(len(c)))
if __name__=='__main__':
    w,k,s,Rn,tl=map(int,sys.argv[1:6]); P=int(sys.argv[6]) if len(sys.argv)>6 else None
    r=run(w,k,s,(lambda c:defects(c)<=-Rn) if Rn<0 else (lambda c:runs(c)<=Rn),tl,P)
    h={}
    for es,b,l in r['D']:
        if len(es)!=w+k: h[len(es)]=round(h.get(len(es),0)+l,2)
    print((w,k,s),'runs<=' if Rn>0 else 'period-2 breaks<=',abs(Rn),'cycles',r['cycles'],'edges',r['edges'],'gain over cycle count %.4f'%r['gain'],'' if r['conv'] else '(stopped early: valid but not the best)',f"{r['time']:.1f}s",dict(sorted(h.items())),flush=True)
