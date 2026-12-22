"""Re-prove 'charges >= T' for one cell from scratch pieces: pick a small set of conflicts that already forces it,
refute each of those with CP-SAT (integer positions, separate encoding), then re-solve the hitting problem with HiGHS.
usage: w k s T procs"""
import sys,json,os,math
W,K_,S_,T,NP=map(int,sys.argv[1:6]); sys.argv=[sys.argv[0],str(W),str(K_),str(S_)]
from ihs import pool,g_count,necklaces
from pysat.solvers import Solver
from pysat.card import ITotalizer
import verify_confl as V
from multiprocessing import Pool
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import lil_matrix
def pick():
    P=list(pool(W,K_,S_)); cyc=sorted({c for K in P for c,_ in K}); Z=1+max(z for K in P for _,z in K); v={}; nv=0
    for c in cyc:
        for j in range(Z): nv+=1; v[c,j]=nv
    sel=list(range(nv+1,nv+1+len(P))); nv+=len(P)
    tot=ITotalizer(lits=[v[c,j] for c in cyc for j in range(Z)],ubound=T-g_count(W,K_,S_),top_id=nv)
    S=Solver('glucose4',bootstrap_with=tot.cnf.clauses)
    for c in cyc:
        for j in range(Z-1): S.add_clause([-v[c,j+1],v[c,j]])
    for i,K in enumerate(P): S.add_clause([-sel[i]]+[v[c,z] for c,z in K])
    S.add_clause([-tot.rhs[T-1-g_count(W,K_,S_)]])   # total exceptions <= T-1-g
    A=sel
    for _ in range(6):
        assert not S.solve(assumptions=A),'pool does not force the bound'
        B=S.get_core(); 
        if len(B)==len(A): break
        A=B
    return [P[a-sel[0]] for a in A]
if __name__=='__main__':
    Q=pick(); print((W,K_,S_),'conflicts needed',len(Q),flush=True)
    KK=[[(''.join(map(str,c)),z) for c,z in K] for K in Q]
    with Pool(NP) as p: R=p.map(V.refute,KK,chunksize=1)
    ok=[K for K,r in zip(KK,R) if r=='INFEASIBLE']; print('  re-proved',len(ok),'others',[r for r in R if r!='INFEASIBLE'],flush=True)
    json.dump(ok,open(V.C+f'cert-w{W}-k{K_}-s{S_}-{T}.json','w'))
