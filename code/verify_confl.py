"""Second, separate check of an exact result from ihs.py.
1) every conflict is re-proved infeasible by CP-SAT with integer positions (different encoding and solver);
2) the least total of exceptions hitting all conflicts is re-solved by HiGHS MILP. usage: w k s [conflict file]
Without a file it reads the groups that ihs.py left in ../.cache/."""
import sys,json,os,math
from multiprocessing import Pool
from ortools.sat.python import cp_model
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import lil_matrix
C=os.path.dirname(os.path.abspath(__file__))+'/../.cache/'
w,k,s=map(int,sys.argv[1:4]); n=w+k; M=s**(n-1)
def edges(c):
    c=[int(x) for x in c]; p=len(c); return [int(''.join(str(c[(i+j)%p]) for j in range(n)),s) for i in range(p)]
def refute(K):
    m=cp_model.CpModel(); x=[m.NewIntVar(0,w-1,'') for _ in range(M)]
    for e in range(M*s): m.Add(x[e%M]>=x[e//s]-1)
    for c,z in K:
        ys=[]
        for e in edges(c):
            y=m.NewBoolVar(''); m.Add(x[e%M]==x[e//s]-1).OnlyEnforceIf(y.Not()); ys.append(y)
        m.Add(sum(ys)<=math.ceil(len(c)/w)+z)
    S=cp_model.CpSolver(); S.parameters.num_workers=1; S.parameters.max_time_in_seconds=60
    return S.StatusName(S.Solve(m))
if __name__=='__main__':
    KK=json.load(open(sys.argv[4] if len(sys.argv)>4 else C+f'confl-w{w}-k{k}-s{s}.json'))
    with Pool(int(os.environ.get('NP','2'))) as p: R=p.map(refute,KK,chunksize=1)
    good=[K for K,r in zip(KK,R) if r=='INFEASIBLE']; print((w,k,s),'conflicts',len(KK),'re-proved',len(good))
    cyc=sorted({c for K in good for c,_ in K}); Z=1+max(z for K in good for _,z in K); ix={(c,j):i*Z+j for i,c in enumerate(cyc) for j in range(Z)}
    A=lil_matrix((len(good)+len(cyc)*(Z-1),len(ix))); lo=[]
    for i,K in enumerate(good):
        for c,z in K: A[i,ix[c,z]]=1
        lo.append(1)
    r=len(good)
    for c in cyc:
        for j in range(Z-1): A[r,ix[c,j]]=1; A[r,ix[c,j+1]]=-1; r+=1; lo.append(0)
    R=milp(np.ones(len(ix)),constraints=LinearConstraint(A.tocsr(),lb=np.array(lo)),integrality=np.ones(len(ix)),bounds=Bounds(0,1),options=dict(time_limit=60))
    from bounds import g_count
    print('  least exceptions',R.fun,'dual bound',R.mip_dual_bound,'=> charges >=',g_count(w,k,s)+math.ceil(R.mip_dual_bound-1e-6),R.message[:40])
