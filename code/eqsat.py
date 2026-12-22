"""Find a (w,k,s)-forward scheme with exactly g+1 charges: every n-necklace tight except one designated chain cycle."""
import sys,math,json,os
from ortools.sat.python import cp_model
from fwdcp import necklaces,cyc_edges,check
def run(w,k,s,a,tl,workers=4,sym=False):
    n=w+k; M=s**(n-1); m=cp_model.CpModel(); T=m.NewConstant(1); Z=m.NewConstant(0)
    b=[[T]+[m.NewBoolVar('') for _ in range(w-1)]+[Z] for _ in range(M)]
    y=[m.NewBoolVar('') for _ in range(M*s)]
    for u in range(M):
        for j in range(1,w-1): m.AddImplication(b[u][j+1],b[u][j])
    for e in range(M*s):
        u,v=e//s,e%M
        for j in range(w):
            if 1<=j and j+1<w: m.AddImplication(b[u][j+1],b[v][j])
            if j+1<w or j>0:
                cl=[y[e]]
                if j>0: cl.append(b[v][j].Not())
                if j+1<w: cl.append(b[u][j+1])
                m.AddBoolOr(cl)
    sp=(0,)*a+(1,)*(n-a)
    for d in range(1,n+1):
        if n%d: continue
        for c in necklaces(d,s):
            t=math.ceil(d/w)+(c==sp)
            es=[y[e] for e in cyc_edges(c,n,s)]
            if t==1: m.AddExactlyOne(es)
            else: m.Add(sum(es)==t)
    S=cp_model.CpSolver(); S.parameters.max_time_in_seconds=tl; S.parameters.num_workers=workers
    st=S.StatusName(S.Solve(m))
    f=[sum(S.Value(b[u][j]) for j in range(1,w)) for u in range(M)] if st in('OPTIMAL','FEASIBLE') else None
    return st,(check(f,w,k,s) if f else None),f,S.WallTime()
if __name__=='__main__':
    w,k,s,tl=map(int,sys.argv[1:5]); n=w+k
    for a in sorted(range(1,n),key=lambda a:abs(a-n/2)):
        st,c,f,t=run(w,k,s,a,tl); print(w,k,s,'a=',a,st,c,round(t,1),flush=True)
        if f:
            json.dump(f,open(f"{os.path.dirname(os.path.abspath(__file__))}/../.cache/sols/w{w}-k{k}-s{s}-{c}.json",'w')); break
