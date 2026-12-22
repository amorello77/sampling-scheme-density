"""Independent audit of one LP bound: rebuild the dual from cyclp2, then re-check every closed walk and the load by integers only.
usage: w k s seconds"""
import sys,math
from fractions import Fraction
from collections import defaultdict
import cyclp2, numpy as np
def audit(w,k,s,tl):
    """re-solve, keeping explicit walks; then verify from scratch without the orbit code"""
    import cyclp
    v,conv,it,D,y=cyclp.run(w,k,s,tl)       # un-reduced LP: rows are explicit edge lists in walk order or cyc_edges order
    n=w+k; E=s**n; M=E//s; load=defaultdict(Fraction); tot=Fraction(0)
    for es,b,l in D:
        q=Fraction(int(l*10**9),10**9)
        # closed walk <=> balanced and connected; check order-free: Eulerian condition
        indeg=defaultdict(int)
        for e in es: indeg[e//s]+=1; indeg[e%M]-=1
        assert not any(indeg.values()); 
        adj=defaultdict(set)
        for e in es: adj[e//s].add(e%M); adj[e%M].add(e//s)
        st=[es[0]//s]; seen={st[0]}
        while st:
            for t in adj[st.pop()]:
                if t not in seen: seen.add(t); st.append(t)
        assert seen==set(adj)
        assert b==-(-len(es)//w)
        tot+=q*b
        for e in es: load[e]+=q
    f=max(Fraction(1),max(load.values())); return tot/f
if __name__=='__main__':
    w,k,s,tl=map(int,sys.argv[1:5]); c=audit(w,k,s,tl); print((w,k,s),'audited bound',float(c),'->',math.ceil(c))
