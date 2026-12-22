"""Exact search whose master problem also knows the cycle LP: fractional charges y_e obeying all known closed-walk
inequalities, integer exceptions per n-cycle, plus the pooled conflicts. usage: w k s seconds seed"""
import sys,math,time,json,os,random,itertools
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csr_matrix
import ihs, cyclp
from ihs import *
def symmaps(n,s):
    E=s**n; e=np.arange(E); d=np.stack([(e//s**(n-1-i))%s for i in range(n)]); pw=np.array([s**(n-1-i) for i in range(n)]); out=[]
    for p in itertools.permutations(range(s)):
        q=np.array(p)[d]; out+= [pw@q,pw@q[::-1]]
    return out
def run(w,k,s,tl,seed):
    t0=time.time(); tend=t0+tl; n=w+k; E=s**n; g=g_count(w,k,s); rng=random.Random(seed)
    O=Oracle(w,k,s); cyc=[c for c in O.cyc if len(c)>1]; ces={c:cyc_edges(c,n,s) for c in cyc}
    v,conv,it,D,y=cyclp.run(w,k,s,min(40,tl/3)); maps=symmaps(n,s); walks={}
    for es,b,l in D:
        for m in maps: walks[tuple(sorted(int(m[e]) for e in es))]=b
    walks=[(np.array(a),b) for a,b in walks.items()]
    Z=3; ix={c:E+i*Z for i,c in enumerate(cyc)}; nv=E+len(cyc)*Z
    confl=pool(w,k,s); best=None; lo=math.ceil(v-1e-6); C=os.path.dirname(os.path.abspath(__file__))+'/../.cache/'
    print(f'  setup {time.time()-t0:.0f}s LP {v:.3f} walks {len(walks)} conflicts {len(confl)}',flush=True)
    while time.time()<tend:
        I=[];J=[];V=[];lb=[];ub=[];r=0
        for a,b in walks: I+=[r]*len(a);J+=list(a);V+=[1]*len(a);lb.append(b);ub.append(np.inf);r+=1
        for c in cyc:
            es=ces[c]; I+=[r]*(len(es)+Z);J+=es+[ix[c]+j for j in range(Z)];V+=[1]*len(es)+[-1]*Z;lb.append(O.t[c]);ub.append(np.inf);r+=1   # count >= t + (levels switched on); no cap, so valid for every scheme
            for j in range(Z-1): I+=[r,r];J+=[ix[c]+j,ix[c]+j+1];V+=[1,-1];lb.append(0);ub.append(np.inf);r+=1
        for K in confl:
            for c,z in K:
                if z<Z: I.append(r);J.append(ix[c]+z);V.append(1)
            # exceptions above Z are dropped from the model, so a conflict that needs them would be too strong: relax it
            lb.append(1 if all(z<Z for _,z in K) else 0);ub.append(np.inf);r+=1
        A=csr_matrix((V,(I,J)),shape=(r,nv)); integ=np.r_[np.zeros(E),np.ones(nv-E)]; cost=np.r_[np.ones(E),np.zeros(nv-E)]
        R=milp(cost+0*rng.random(),constraints=LinearConstraint(A,np.array(lb,float),np.array(ub,float)),integrality=integ,bounds=Bounds(0,1),options=dict(time_limit=max(5,min(90,tend-time.time()))))
        if R.mip_dual_bound is not None: lo=max(lo,math.ceil(R.mip_dual_bound-1e-5))
        print(f'  {time.time()-t0:4.0f}s master bound {R.mip_dual_bound} incumbent {R.fun} conflicts {len(confl)} lower {lo} best {best}',flush=True)
        if R.x is None or (best is not None and lo>=best): break
        z={c:int(round(sum(R.x[ix[c]:ix[c]+Z]))) for c in cyc}; caps=dict(z)
        while time.time()<tend:
            ok,q=O.ask(caps)
            if ok:
                ch=check(q,w,k,s)
                if best is None or ch<best: best=ch; json.dump(q,open(C+f'sols/w{w}-k{k}-s{s}-{ch}.json','w'))
                break
            K=O.shrink(dict(q),rng,min(tend,time.time()+15)); confl|=symm(K.items(),s)
            for c in K: caps[c]+=4
        dump(confl,w,k,s,f'm{seed}')
    print((w,k,s),'lower',lo,'best found here',best,'conflicts',len(confl),flush=True)
if __name__=='__main__': run(*map(int,sys.argv[1:6]))
