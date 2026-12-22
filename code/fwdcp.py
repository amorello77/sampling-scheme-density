
import sys,math,json,time,itertools,os
from ortools.sat.python import cp_model
def check(f,w,k,s):
    """independent: f list over s^(w+k-1) windows (base-s, leftmost most significant). returns charged count or None if not forward"""
    l=w+k-1; M=s**l; c=0
    assert len(f)==M and all(0<=v<w for v in f)
    for e in range(M*s):
        a=f[e//s]; b=f[e%M]+1      # absolute positions in the (w+k)-mer
        if b<a: return None
        if a!=b: c+=1
    return c
def necklaces(n,s):
    a=[0]*(n+1); out=[]
    def g(t,p):
        if t>n:
            if p==n: out.append(tuple(a[1:n+1]))
        else:
            a[t]=a[t-p]; g(t+1,p)
            for j in range(a[t-p]+1,s): a[t]=j; g(t+1,t)
    g(1,1); return out          # Lyndon words = aperiodic necklaces
def cyc_edges(c,n,s):
    p=len(c); r=[]
    for i in range(p):
        v=0
        for j in range(n): v=v*s+c[(i+j)%p]
        r.append(v)
    return r
def solve(w,k,s,tl,hint=None,maxcyc=None,workers=4,target=None,lb=None,log=False,sym=None):
    l=w+k-1; M=s**l; E=M*s; n=w+k
    m=cp_model.CpModel(); T=m.NewConstant(1); Fz=m.NewConstant(0)
    b=[[T]+[m.NewBoolVar('') for _ in range(w-1)]+[Fz] for _ in range(M)]
    y=[m.NewBoolVar('') for _ in range(E)]
    for u in range(M):
        for j in range(1,w-1): m.AddImplication(b[u][j+1],b[u][j])
    for e in range(E):
        u,v=e//s,e%M
        for j in range(0,w):
            if 1<=j and j+1<w: m.AddImplication(b[u][j+1],b[v][j])
            cl=[y[e]]
            if j>0: cl.append(b[v][j].Not())
            if j+1<w: cl.append(b[u][j+1])
            m.AddBoolOr(cl)
    mc=maxcyc or n+2
    nc=0
    for p in range(1,mc+1):
        if p%w==0 and p>w: continue
        for c in necklaces(p,s):
            es=cyc_edges(c,n,s)
            if len(set(es))<p: continue
            m.AddLinearConstraint(sum(y[e] for e in es),math.ceil(p/w),p); nc+=1
    if sym=='comp':
        for u in range(M):
            for j in range(1,w): m.Add(b[u][j]==b[M-1-u][j])
    obj=sum(y)
    if lb: m.Add(obj>=lb)
    if target: m.Add(obj<=target)
    else: m.Minimize(obj)
    if hint:
        for u in range(M):
            for j in range(1,w): m.AddHint(b[u][j],hint[u]>=j)
        for e in range(E): m.AddHint(y[e],hint[e//s]!=hint[e%M]+1)
    S=cp_model.CpSolver(); S.parameters.max_time_in_seconds=tl; S.parameters.num_workers=workers; S.parameters.log_search_progress=log
    st=S.Solve(m); name=S.StatusName(st)
    f=None
    if name in('OPTIMAL','FEASIBLE'): f=[sum(S.Value(b[u][j]) for j in range(1,w)) for u in range(M)]
    return name,(check(f,w,k,s) if f else None),(None if target else math.ceil(S.BestObjectiveBound()-1e-6)),f,S.WallTime()
if __name__=='__main__':
    w,k,s,tl=map(int,sys.argv[1:5]); r=solve(w,k,s,tl); print(w,k,s,r[0],r[1],r[2],round(r[4],1))
