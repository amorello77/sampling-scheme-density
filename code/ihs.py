"""Exact minimum charge count by implicit hitting sets.
charges = sum over the n-necklaces c (n=w+k, lengths dividing n) of count(c), count(c) >= t_c=ceil(|c|/w).
z_c = count(c)-t_c.  Master: min sum z_c subject to the conflicts found so far.
Oracle (incremental SAT, assumptions 'count(c) <= t_c+z_c'): either a scheme with those caps, or a conflict
'not all of these cycles can keep these caps', shrunk, and mirrored by letter swap and reversal.
Master optimum is a valid lower bound at every step. usage: w k s seconds [seed]"""
import sys,math,time,json,os,random
from pysat.solvers import Solver
from pysat.card import ITotalizer
from ortools.sat.python import cp_model
from fwdcp import necklaces,cyc_edges,check
from bounds import g_count,old_bound,new_bound
def canon(c): return min(c[i:]+c[:i] for i in range(len(c)))
B=int(os.environ.get('BUD','3000'))
class Oracle:
    def __init__(o,w,k,s,extra=2,solver=os.environ.get('SAT','glucose4')):
        o.w,o.k,o.s=w,k,s; n=o.n=w+k; M=o.M=s**(n-1); o.nv=0
        o.S=Solver(name=solver); new=o.new; add=o.S.add_clause
        o.b=b=[[None]+[new() for _ in range(w-1)] for _ in range(M)]
        o.y=y=[new() for _ in range(M*s)]
        for u in range(M):
            for j in range(1,w-1): add([-b[u][j+1],b[u][j]])
        for e in range(M*s):
            u,v=e//s,e%M
            for j in range(w):
                if 1<=j and j+1<w: add([-b[u][j+1],b[v][j]])
                cl=[y[e]]
                if j>0: cl.append(-b[v][j])
                if j+1<w: cl.append(b[u][j+1])
                add(cl)
        o.cyc=[];o.t={};o.tot={}
        for d in range(1,n+1):
            if n%d: continue
            for c in necklaces(d,s):
                es=[y[e] for e in cyc_edges(c,n,s)]; t=math.ceil(d/w); o.t[c]=t; o.cyc.append(c)
                if d==1: add([es[0]]); continue
                T=ITotalizer(lits=es,ubound=min(d,t+4),top_id=o.nv); o.nv=T.top_id
                for cl in T.cnf.clauses: add(cl)
                o.tot[c]=T
        # implied window clauses: any w consecutive steps contain a charge (helps propagation)
        for d in range(1,n+1+extra):
            if d%w==0 and d>w: continue
            for c in necklaces(d,s):
                es=cyc_edges(c,n,s)
                if len(es)<=w: add([y[e] for e in es])
                else:
                    for i in range(d): add([y[es[(i+j)%d]] for j in range(w)])
    def new(o): o.nv+=1; return o.nv
    def lit(o,c,z):   # assumption: count(c) <= t_c+z ; None when vacuous
        T=o.tot.get(c); i=o.t[c]+z
        return None if T is None or z>=4 or i>=len(T.rhs) else -T.rhs[i]
    def ask(o,caps,budget=None):
        L={}
        for c,z in caps.items():
            l=o.lit(c,z)
            if l is not None: L[l]=(c,z)
        if budget and hasattr(o.S.solver,'conf_budget') and 'cadical' not in os.environ.get('SAT',''):
            o.S.conf_budget(budget); r=o.S.solve_limited(assumptions=list(L))
            if r is None: return None,None
        else: r=o.S.solve(assumptions=list(L))
        if r:
            m=set(x for x in o.S.get_model() if x>0)
            return True,[sum(b in m for b in o.b[u][1:]) for u in range(o.M)]
        return False,{L[l][0]:L[l][1] for l in (o.S.get_core() or [])}
    def shrink(o,core,rng,tend):
        ks=list(core); rng.shuffle(ks)
        for c in ks:
            if c not in core or time.time()>tend: continue
            tr={a:b for a,b in core.items() if a!=c}
            ok,r=o.ask(tr,B)
            if ok is False: core=r
        # raise caps where the conflict survives
        for c in list(core):
            while time.time()<tend and o.lit(c,core[c]+1) is not None:
                tr=dict(core); tr[c]+=1; ok,r=o.ask(tr,B)
                if ok is not False: break
                core=dict(r) if c in r else r
                if c not in core: break
        return core
    def polish(o,f,cyc,rng,tend,cb):
        """descend from scheme f: lower one cap, else lower two and raise one"""
        w,k,s=o.w,o.k,o.s
        while time.time()<tend:
            z={c:v-o.t[c] for c,v in counts(f,w,k,s,cyc).items()}; pos=[c for c in cyc if z[c]>0]; rng.shuffle(pos); hit=False
            for c in pos:
                caps=dict(z); caps[c]-=1; ok,r=o.ask(caps,B)
                if ok: f=r; hit=True; break
            if not hit:
                mv=[(a,b,c) for i,a in enumerate(pos) for b in pos[i:] for c in cyc if c!=a and c!=b and (a!=b or z[a]>1)]
                rng.shuffle(mv)
                for a,b,c in mv:
                    if time.time()>tend: break
                    caps=dict(z); caps[a]-=1; caps[b]-=1; caps[c]+=1; ok,r=o.ask(caps,B)
                    if ok: f=r; hit=True; break
            if not hit: break
            cb(f)
        return f
def counts(f,w,k,s,cyc):
    n=w+k; M=s**(n-1); out={}
    for c in cyc: out[c]=sum(f[e//s]!=f[e%M]+1 for e in cyc_edges(c,n,s))
    return out
def master(cyc,confl,tl,zmax,lo,seed):
    m=cp_model.CpModel(); L={c:[m.NewBoolVar('') for _ in range(zmax)] for c in cyc}
    for c in cyc:
        for j in range(zmax-1): m.AddImplication(L[c][j+1],L[c][j])
    for K in confl: m.AddBoolOr([L[c][z] for c,z in K if z<zmax])
    obj=sum(x for c in cyc for x in L[c]); m.Add(obj>=lo); m.Minimize(obj)
    S=cp_model.CpSolver(); S.parameters.max_time_in_seconds=tl; S.parameters.num_workers=2; S.parameters.random_seed=seed
    st=S.StatusName(S.Solve(m))
    if st not in('OPTIMAL','FEASIBLE'): return None,lo,False
    z={c:sum(S.Value(x) for x in L[c]) for c in cyc}
    return z,max(lo,math.ceil(S.BestObjectiveBound()-1e-6)),st=='OPTIMAL'
def symm(K,s):
    out=set()
    for rev in(0,1):
        for sw in((0,1) if s==2 else (0,)):
            out.add(frozenset((canon(tuple((s-1-x if sw else x) for x in (c[::-1] if rev else c))),z) for c,z in K))
    return out
def dump(confl,w,k,s,seed):
    C=os.path.dirname(os.path.abspath(__file__))+'/../.cache/'; p=C+f'confl-w{w}-k{k}-s{s}-r{seed}.json'
    json.dump([[(''.join(map(str,c)),z) for c,z in K] for K in confl],open(p+'.tmp','w')); os.replace(p+'.tmp',p)
def pool(w,k,s):
    import glob
    C=os.path.dirname(os.path.abspath(__file__))+'/../.cache/'; out=set()
    for p in glob.glob(C+f'confl-w{w}-k{k}-s{s}*.json'):
        for K in json.load(open(p)): out|={frozenset((tuple(map(int,c)),z) for c,z in K)}
    # keep only the strongest: drop a conflict that another one implies
    L=sorted(out,key=len); keep=[]
    for K in L:
        d=dict(K)
        if not any(all(c in d and d[c]<=z for c,z in Q) for Q in keep if len(Q)<=len(K)): keep.append(K)
    return set(keep)
def solve(w,k,s,tl,seed=0,verbose=True,floor=0,save=None):
    t0=time.time(); tend=t0+tl; pol=float(os.environ.get('POL','6')); rng=random.Random(seed); O=Oracle(w,k,s); g=g_count(w,k,s)
    cyc=[c for c in O.cyc if len(c)>1]; confl=pool(w,k,s); lo=max(0,new_bound(w,k,s)-g); best=None; bestf=None; it=0; last=t0; lo=max(lo,floor-g)
    while time.time()<tend:
        z,lo,opt=master(cyc,confl,float(os.environ.get('MT','20')),4,lo,seed+it)
        if z is None: break
        if best is not None and g+lo>=best: break
        # collect several disjoint-ish conflicts per master call: relax each found core's cycles and ask again
        caps=dict(z); first=True
        while time.time()<tend:
            ok,r=O.ask(caps)
            if ok:
                ch=check(r,w,k,s)
                def cb(f):
                    nonlocal best,bestf
                    ch=check(f,w,k,s)
                    if best is None or ch<best:
                        best,bestf=ch,f
                        if save: json.dump(f,open(save.format(ch),'w'))
                cb(r)
                if first and opt: lo=max(lo,ch-g)
                elif best>g+lo: O.polish(r,cyc,rng,min(tend,time.time()+pol),cb)
                break
            if not r: raise SystemExit('oracle infeasible with no assumptions')
            K=O.shrink(dict(r),rng,min(tend,time.time()+15)); confl|=symm(K.items(),s); it+=1; first=False
            for c in K: caps[c]=caps[c]+4
        if verbose and time.time()-last>10: last=time.time(); dump(confl,w,k,s,seed); print(f'  {last-t0:5.0f}s conflicts {len(confl)} lower {g+lo} best {best}',flush=True)
    return dict(w=w,k=k,s=s,g=g,lower=g+lo,best=best,conflicts=confl,f=bestf,time=time.time()-t0)
if __name__=='__main__':
    w,k,s,tl=map(int,sys.argv[1:5]); seed=int(sys.argv[5]) if len(sys.argv)>5 else 0
    C=os.path.dirname(os.path.abspath(__file__))+'/../.cache/'
    fl=0
    try: fl=json.load(open(C+f'lp-w{w}-k{k}-s{s}.json'))['lower']
    except FileNotFoundError: pass
    r=solve(w,k,s,tl,seed,floor=fl,save=C+f'sols/w{w}-k{k}-s{s}-{{}}.json')
    print((w,k,s),'g',r['g'],'lower',r['lower'],'best',r['best'],'EXACT' if r['lower']==r['best'] else 'open','conflicts',len(r['conflicts']),round(r['time'],1),'s',flush=True)
    dump(r['conflicts'],w,k,s,seed)
