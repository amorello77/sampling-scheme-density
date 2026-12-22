"""min total defect: each n-necklace c gets ceil(|c|/w)+z_c charges; charges = g + sum z. usage: w k s tl workers [cap]"""
import sys,math,json,os
from ortools.sat.python import cp_model
from fwdcp import necklaces,cyc_edges,check
from bounds import *
def run(w,k,s,tl,workers,cap=None,hint=None):
    n=w+k; M=s**(n-1); m=cp_model.CpModel(); T=m.NewConstant(1); Z=m.NewConstant(0)
    b=[[T]+[m.NewBoolVar('') for _ in range(w-1)]+[Z] for _ in range(M)]
    y=[m.NewBoolVar('') for _ in range(M*s)]
    for u in range(M):
        for j in range(1,w-1): m.AddImplication(b[u][j+1],b[u][j])
    for e in range(M*s):
        u,v=e//s,e%M
        for j in range(w):
            if 1<=j and j+1<w: m.AddImplication(b[u][j+1],b[v][j])
            cl=[y[e]]
            if j>0: cl.append(b[v][j].Not())
            if j+1<w: cl.append(b[u][j+1])
            m.AddBoolOr(cl)
    z=[]
    zs={}
    for d in range(1,n+1):
        if n%d: continue
        for c in necklaces(d,s):
            es=[y[e] for e in cyc_edges(c,n,s)]; t=math.ceil(d/w)
            if t==1 and d<=1: m.AddExactlyOne(es); continue
            q=m.NewIntVar(0,d-t,''); z.append(q); zs[c]=q; m.Add(sum(es)==t+q)
    ex=excess(w,k,s); g=g_count(w,k,s); lo=max(ex,new_bound(w,k,s)-g)
    r=(n-1)%w+1
    if r>1:
        L=w-r+2
        for p in range(s):
            for q in range(p+1,s):
                for a0 in range(1,n-L+1): m.Add(sum(zs[(p,)*a+(q,)*(n-a)] for a in range(a0,a0+L))>=1)
    m.Add(sum(z)>=lo)
    if cap is not None: m.Add(sum(z)<=cap)
    m.Minimize(sum(z))
    if hint:
        for u in range(M):
            for j in range(1,w): m.AddHint(b[u][j],hint[u]>=j)
    S=cp_model.CpSolver(); S.parameters.max_time_in_seconds=tl; S.parameters.num_workers=workers
    st=S.StatusName(S.Solve(m)); f=None
    if st in('OPTIMAL','FEASIBLE'): f=[sum(S.Value(b[u][j]) for j in range(1,w)) for u in range(M)]
    return st,(check(f,w,k,s) if f else None),g+math.ceil(S.BestObjectiveBound()-1e-6),new_bound(w,k,s),f,S.WallTime()
if __name__=='__main__':
    w,k,s,tl,wk=map(int,sys.argv[1:6]); st,c,bd,nb,f,t=run(w,k,s,tl,wk)
    print((w,k,s),st,'charged',c,'| proved bound',bd,'| old LB',old_bound(w,k,s),'new LB',nb,'|',round(t,1),'s',flush=True)
    if f: json.dump(f,open(f"{os.path.dirname(os.path.abspath(__file__))}/../.cache/sols/w{w}-k{k}-s{s}-{c}.json",'w'))
