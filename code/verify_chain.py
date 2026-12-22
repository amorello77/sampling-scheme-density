"""Independent finite check of the obstruction lemma: exhaustive propagation over sampled positions, no CP solver.
For chain cycles C_a=0^a1^(n-a), decide by DP whether consecutive tight cycles are compatible.
State between C_a and C_(a+1) is only (x(U_a), x(V_a)), the two shared windows."""
import math
def paths(L,w):
    """R[c][x]->set of end positions after L steps with c charges"""
    R={(x,0,x) for x in range(w)}
    for _ in range(L):
        N=set()
        for (x0,c,x) in R:
            if x>0: N.add((x0,c,x-1))
            for y in range(x,w): N.add((x0,c+1,y))
        R=N
    d={}
    for x0,c,x in R: d.setdefault((x0,x),set()).add(c)
    return d
def longest(w,k):
    n=w+k; t=math.ceil(n/w); P=[paths(L,w) for L in range(n)]
    def step(st,a):  # st: set of (u_{a-1},v_{a-1}); returns possible (u_a,v_a) with C_a tight
        out=set()
        for ua in range(w):
            for va in range(w):
                for (u0,v0) in st:
                    if u0<ua-1 or va<v0-1: continue
                    e=(u0!=ua-1)+(va!=v0-1)
                    for c1 in P[a-1].get((u0,v0),()):
                        if e+c1<=t and any(e+c1+c2<=t for c2 in P[n-1-a].get((va,ua),())): out.add((ua,va)); break
                    else: continue
                    break
        return out
    best=0; mn=None; L=w-((n-1)%w+1)+2; ok=True
    for a0 in range(1,n):
        st={(x,y) for x in range(w) for y in range(w)} if a0>1 else {(x,x) for x in range(w)}
        ln=0
        for a in range(a0,n):
            st=step(st,a)
            if a==n-1: st={(x,y) for x,y in st if x==y}
            if not st: break
            ln+=1
        if ln>=L: ok=False
        best=max(best,ln)
    return ok,best,L
if __name__=='__main__':
    from multiprocessing import Pool
    J=[(w,k) for w in range(2,10) for k in range(2,19) if (w+k)%w!=1%w]
    with Pool(4) as p: R=p.starmap(longest,J,chunksize=1)
    print('cells',len(J),'lemma holds in',sum(r[0] for r in R),'| longest compatible chain equals L-1 in',sum(r[1]==r[2]-1 for r in R))
    print([ (j,r) for j,r in zip(J,R) if not r[0]][:10])
