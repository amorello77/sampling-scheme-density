"""Cycle LP: min sum y_e over n-mers e, subject to sum_{e in c} y_e >= ceil(|c|/w) for EVERY closed walk c of the
de Bruijn graph (length <= P). Dual = best fractional partition of the graph into closed walks.
Rounded up it is a valid lower bound for forward schemes. Cuts found by min-plus closed-walk DP.
usage: w k s seconds [Pmult]"""
import sys,math,time,json,os
import numpy as np, numba as nb
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from fwdcp import necklaces,cyc_edges
from bounds import g_count,old_bound,new_bound
@nb.njit(parallel=False,cache=True)
def walks(y,M,s,P,src):
    """d[p][v]: least weight of a walk of length p from src to v, with predecessor edge first letters"""
    INF=1e9; d=np.full((P+1,M),INF); pr=np.zeros((P+1,M),np.int32); d[0,src]=0
    for p in range(1,P+1):
        for v in range(M):
            # predecessors u of v: u = a*s^(n-2) + v//s ; edge e = u*s + v%s
            b=INF; ba=0; r=v//s; top=M//s
            for a in range(s):
                u=a*top+r; x=d[p-1,u]+y[u*s+v%s]
                if x<b: b=x; ba=u
            d[p,v]=b; pr[p,v]=ba
    return d,pr
def run(w,k,s,tl,P=None,verbose=False):
    t0=time.time(); n=w+k; M=s**(n-1); E=M*s; P=P or 3*w+1
    rows=[];rhs=[];seen=set()
    def addc(es,b):
        key=tuple(sorted(es))
        if (key) in seen: return False
        seen.add(key); rows.append(es); rhs.append(b); return True
    for d in range(1,n+3):
        for c in necklaces(d,s): addc(cyc_edges(c,n,s),math.ceil(d/w))
    val=0;it=0;conv=False
    while True:
        I=np.concatenate([np.full(len(r),i) for i,r in enumerate(rows)]); J=np.concatenate([np.array(r) for r in rows])
        A=csr_matrix((np.ones(len(I)),(I,J)),shape=(len(rows),E))
        R=linprog(np.ones(E),A_ub=-A,b_ub=-np.array(rhs,float),bounds=(0,None),method='highs')
        val=R.fun; y=np.maximum(R.x,0); lam=-R.ineqlin.marginals; it+=1
        new=0
        for src in range(M):
            d,pr=walks(y,M,s,P,src)
            for p in range(1,P+1):
                if d[p,src]<math.ceil(p/w)-1e-6:
                    es=[];v=src
                    for q in range(p,0,-1):
                        u=pr[q,v]; es.append(int(u*s+v%s)); v=u
                    new+=addc(es,math.ceil(p/w))
        if verbose: print(f'   it {it} val {val:.4f} rows {len(rows)} new {new} {time.time()-t0:.0f}s',flush=True)
        if not new: conv=True; break
        if time.time()-t0>tl: break
    return val,conv,it,[(rows[i],rhs[i],lam[i]) for i in range(len(lam)) if lam[i]>1e-7],y
if __name__=='__main__':
    w,k,s,tl=map(int,sys.argv[1:5]); P=int(sys.argv[5]) if len(sys.argv)>5 else None
    v,conv,it,D,y=run(w,k,s,tl,P)
    h={}
    for r,b,l in D: h[len(r)]=round(h.get(len(r),0)+l,3)
    print((w,k,s),'cycle LP',round(v,4),'-> lower',math.ceil(v-1e-5),'converged' if conv else 'NOT converged','| g',g_count(w,k,s),'old',old_bound(w,k,s),'chain bound',new_bound(w,k,s),'| lengths used',dict(sorted(h.items())),flush=True)
