"""Find low-charge forward schemes: CP-SAT minimisation with every closed-walk cut from the cycle linear program added
(valid for all schemes, so the solver's bound is also valid). Optional hint: a saved scheme.
usage: w k s seconds workers [hint.json]"""
import sys,math,json,os,glob,re
import numpy as np
from ortools.sat.python import cp_model
import cyclp2
from fwdcp import necklaces,cyc_edges,check
from lpmaster import symmaps
w,k,s,tl,wk=map(int,sys.argv[1:6]); n=w+k; M=s**(n-1); E=M*s; C=os.path.dirname(os.path.abspath(__file__))+'/../.cache/'
r=cyclp2.run(w,k,s,60); maps=symmaps(n,s); walks={}
for es,q in r['walks']:
    for mp in maps: walks[tuple(sorted(int(mp[e]) for e in es))]=-(-len(es)//w)
m=cp_model.CpModel(); y=[m.NewBoolVar('') for _ in range(E)]
b=[[None]+[m.NewBoolVar('') for _ in range(w-1)] for _ in range(M)]
for u in range(M):
    for j in range(1,w-1): m.AddImplication(b[u][j+1],b[u][j])
for e in range(E):
    u,x=e//s,e%M
    for j in range(w):
        if 1<=j and j+1<w: m.AddImplication(b[u][j+1],b[x][j])
        cl=[y[e]]
        if j>0: cl.append(b[x][j].Not())
        if j+1<w: cl.append(b[u][j+1])
        m.AddBoolOr(cl)
for es,q in walks.items(): m.Add(sum(y[e] for e in es)>=q)
for d in range(1,n+1):
    if n%d==0:
        for c in necklaces(d,s): m.Add(sum(y[e] for e in cyc_edges(c,n,s))>=math.ceil(d/w))
hint=sys.argv[6] if len(sys.argv)>6 else None
if hint is None:
    fs=sorted(glob.glob(C+f'sols/w{w}-k{k}-s{s}-*.json'),key=lambda p:int(re.findall(r'-(\d+)\.json',p)[0]))
    hint=fs[0] if fs else None
if hint:
    f=json.load(open(hint))
    for u in range(M):
        for j in range(1,w): m.AddHint(b[u][j],f[u]>=j)
    for e in range(E): m.AddHint(y[e],f[e%M]!=f[e//s]-1)
m.Minimize(sum(y))
class CB(cp_model.CpSolverSolutionCallback):
    def __init__(s_): super().__init__(); s_.best=None
    def on_solution_callback(s_):
        v=int(s_.ObjectiveValue())
        if s_.best is None or v<s_.best:
            s_.best=v; f=[sum(s_.Value(q) for q in b[u][1:]) for u in range(M)]; c=check(f,w,k,s)
            json.dump(f,open(C+f'sols/w{w}-k{k}-s{s}-{c}.json','w')); print(f'   {s_.WallTime():6.1f}s scheme {c} bound {s_.BestObjectiveBound():.0f}',flush=True)
S=cp_model.CpSolver(); S.parameters.max_time_in_seconds=tl; S.parameters.num_workers=wk
cb=CB(); st=S.StatusName(S.Solve(m,cb))
print((w,k,s),st,'best',cb.best,'solver bound',int(S.BestObjectiveBound()),'LP',round(r['lp'],2),'hint',os.path.basename(hint) if hint else None,flush=True)
