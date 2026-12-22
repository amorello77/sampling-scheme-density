"""Simulated annealing over forward schemes (upper bounds only). State f[u] in 0..w-1 for every window u of length w+k-1.
Moves change one window and keep the forward rule f(next) >= f(prev)-1 on all its edges. Starts from the best saved scheme, else f=0.
usage: w k s seconds seed [T0 T1]; env SEEDFROM=w2,k2 starts from a (w2,k2) scheme, CASC=p adds cascade moves, CLAMPFROM=1 starts from the (w+1,k-1) scheme clamped to w-1, ANCHOR=clamp|mod|modfix starts from the anchor scheme of anchors.py, EXT=lam1 anneals over (w+1,k-1) schemes with a rising penalty on position w"""
import sys,os,json,glob,re,time,math
import numpy as np, numba as nb
from fwdcp import check
@nb.njit(cache=True)
def charges(f,s,M):
    c=0
    for e in range(M*s):
        u=e//s; v=e%M
        c+= f[v]!=f[u]-1
    return c
@nb.njit(cache=True)
def sa(f,w,s,M,iters,T0,T1,seed):
    np.random.seed(seed); top=M//s; cur=charges(f,s,M); best=cur; bf=f.copy(); late=iters-iters//20
    for it in range(iters):
        T=T0*(T1/T0)**(it/iters); u=np.random.randint(M); t=np.random.randint(w); old=f[u]
        if t==old: continue
        ok=True; d=0; r=u//s
        for a in range(s):
            p=a*top+r
            if p==u: continue
            if t<f[p]-1: ok=False; break
            d+=(t!=f[p]-1)-(old!=f[p]-1)
        if not ok: continue
        for a in range(s):
            v=(u*s+a)%M
            if v==u: continue
            if f[v]<t-1: ok=False; break
            d+=(f[v]!=t-1)-(f[v]!=old-1)
        if not ok: continue
        if d<=0 or np.random.random()<math.exp(-d/T):
            f[u]=t; cur+=d
            if it>=late and cur<best: best=cur; bf[:]=f   # copying is O(M), so only track the best in the last 5%
    if cur<=best: best=cur; bf[:]=f
    return best,bf
@nb.njit(cache=True)
def sa2(f,w,s,M,iters,T0,T1,seed,pc):
    """as sa, plus with probability pc a cascade move: set f[u]=t, then lift any successor below t-1 to t-1 and repeat
    along successors; lower any predecessor above t+1 to t+1 and repeat along predecessors. Rejected moves are undone."""
    np.random.seed(seed); top=M//s; cur=charges(f,s,M); best=cur; bf=f.copy()
    stk=np.empty(M,np.int64); chg=np.empty(M,np.int64); oldv=np.empty(M,np.int64); mark=np.zeros(M,np.int64); tick=0
    for it in range(iters):
        T=T0*(T1/T0)**(it/iters); u=np.random.randint(M); t=np.random.randint(w)
        if t==f[u]: continue
        tick+=1; nc=0; sp=0; d=0
        # apply with propagation
        oldv[nc]=f[u]; chg[nc]=u; nc+=1; mark[u]=tick
        f[u]=t; stk[sp]=u; sp+=1; bad=False
        while sp>0 and nc<64:
            x=stk[sp-1]; sp-=1; rx=x//s
            for a in range(s):
                v=(x*s+a)%M
                if f[v]<f[x]-1:
                    if mark[v]!=tick: mark[v]=tick; oldv[nc]=f[v]; chg[nc]=v; nc+=1
                    f[v]=f[x]-1; stk[sp]=v; sp+=1
                p=a*top+rx
                if f[x]<f[p]-1:
                    if mark[p]!=tick: mark[p]=tick; oldv[nc]=f[p]; chg[nc]=p; nc+=1
                    f[p]=f[x]+1; stk[sp]=p; sp+=1
        if sp>0: bad=True
        if not bad:
            # delta over edges touching changed windows (count each edge once)
            for i in range(nc):
                x=chg[i]; rx=x//s
                for a in range(s):
                    v=(x*s+a)%M; ov=oldv[i]
                    fv_old=f[v]
                    if mark[v]==tick:
                        for j in range(nc):
                            if chg[j]==v: fv_old=oldv[j]; break
                    d+=(f[v]!=f[x]-1)-(fv_old!=ov-1)
                    p=a*top+rx
                    if mark[p]!=tick: d+=(f[x]!=f[p]-1)-(ov!=f[p]-1)
        if bad or not (d<=0 or np.random.random()<math.exp(-d/T)):
            for i in range(nc-1,-1,-1): f[chg[i]]=oldv[i]
            continue
        cur+=d
        if cur<best: best=cur; bf[:]=f
    return best,bf
@nb.njit(cache=True)
def sa3(f,w,s,M,iters,T0,T1,seed,lam1):
    """Annealing over the larger domain 0..w (a (w+1,k-1) scheme on the same windows), with a penalty lam*(#windows at w)
    whose weight lam rises linearly from 0 to lam1, so the walk ends inside the (w,k) schemes. Returns the final state."""
    np.random.seed(seed); top=M//s; W=w+1
    for it in range(iters):
        fr=it/iters; T=T0*(T1/T0)**fr; lam=lam1*fr; u=np.random.randint(M); t=np.random.randint(W); old=f[u]
        if t==old: continue
        ok=True; d=0.0; r=u//s
        for a in range(s):
            p=a*top+r
            if p==u: continue
            if t<f[p]-1: ok=False; break
            d+=(t!=f[p]-1)-(old!=f[p]-1)
        if not ok: continue
        for a in range(s):
            v=(u*s+a)%M
            if v==u: continue
            if f[v]<t-1: ok=False; break
            d+=(f[v]!=t-1)-(f[v]!=old-1)
        if not ok: continue
        d+=lam*((t==w)-(old==w))
        if d<=0 or np.random.random()<math.exp(-d/T): f[u]=t
    return f
if __name__=='__main__':
    w,k,s,tl,seed=map(int,sys.argv[1:6]); T0=float(sys.argv[6]) if len(sys.argv)>6 else 1.5; T1=float(sys.argv[7]) if len(sys.argv)>7 else 0.05
    n=w+k; M=s**(n-1); C=os.path.dirname(os.path.abspath(__file__))+'/../.cache/'
    fs=sorted(glob.glob(C+f'sols/w{w}-k{k}-s{s}-*.json'),key=lambda p:int(re.findall(r'-(\d+)\.json',p)[0]))
    f=np.array(json.load(open(fs[0])),np.int64) if fs and seed%2==0 else np.zeros(M,np.int64)
    an=os.environ.get('ANCHOR')   # 'clamp' or 'mod': start from the best-suffix anchor scheme of anchors.py (must be forward)
    if an:
        from anchors import best_suffix, score, repair
        b=best_suffix(w+k-1,s); f=np.minimum(b,w-1) if an=='clamp' else b%w
        if an=='modfix': repair(f,s)
        assert score(f,s)[1]==0
    cf=os.environ.get('CLAMPFROM')   # '1': start from the best saved (w+1,k-1) scheme with every choice above w-1 set to w-1 (stays forward)
    if cf:
        g=sorted(glob.glob(C+f'sols/w{w+1}-k{k-1}-s{s}-*.json'),key=lambda p:int(re.findall(r'-(\d+)\.json',p)[0]))
        f=np.minimum(np.array(json.load(open(g[0])),np.int64),w-1)
    sf=os.environ.get('SEEDFROM')   # 'w2,k2': start from the best saved (w2,k2) scheme with w2<w, w2+k2=w+k (valid here as is)
    if sf:
        w2,k2=map(int,sf.split(',')); assert w2<w and w2+k2==w+k
        g=sorted(glob.glob(C+f'sols/w{w2}-k{k2}-s{s}-*.json'),key=lambda p:int(re.findall(r'-(\d+)\.json',p)[0]))
        f=np.array(json.load(open(g[0])),np.int64)
    start=charges(f,s,M); t0=time.time(); sa(f.copy(),w,s,M,1000,T0,T1,seed); el=time.time()-t0
    it=int(2e6); t0=time.time(); sa(f.copy(),w,s,M,it,T0,T1,seed); rate=it/(time.time()-t0)
    casc=float(os.environ.get('CASC','0')); ext=os.environ.get('EXT')
    if ext:   # EXT=lam1: homotopy from (w+1,k-1) schemes, then clamp and polish at low temperature
        tt=max(1,tl-2*(time.time()-t0)-el)
        f=sa3(f,w,s,M,int(rate*0.75*tt),T0,T1,seed,float(ext)); f=np.minimum(f,w-1); print('after homotopy',charges(f,s,M),flush=True)
        best,bf=sa(f,w,s,M,int(rate*0.25*tt),0.3,T1,seed+1)
    elif casc>0:
        sa2(f.copy(),w,s,M,1000,T0,T1,seed,casc); t1=time.time(); sa2(f.copy(),w,s,M,it//4,T0,T1,seed,casc); rate=it/4/(time.time()-t1)
        best,bf=sa2(f,w,s,M,int(rate*max(1,tl-3*(time.time()-t0)-el)),T0,T1,seed,casc)
        assert best==charges(bf,s,M)
    else: best,bf=sa(f,w,s,M,int(rate*max(1,tl-2*(time.time()-t0)-el)),T0,T1,seed)
    c=check(list(map(int,bf)),w,k,s); json.dump(list(map(int,bf)),open(C+f'sols/w{w}-k{k}-s{s}-{c}.json','w'))
    print((w,k,s),'seed',seed,'start',start,'annealed',c,f'{rate/1e6:.0f}M moves/s',flush=True)
