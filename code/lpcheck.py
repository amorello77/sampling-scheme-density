"""Check a saved cycle-splitting certificate with integers only (no solver, no shared code).
A certificate lists closed walks of (w+k)-mers with integer weights (units of 1e-9). Each walk is averaged over all letter
permutations and reversal. Checks: every walk is closed and connected; total use of any (w+k)-mer, after scaling, is <= 1.
Then every forward scheme charges at least sum(weight * ceil(length/w)). usage: lpcheck.py certificate.json ..."""
import sys,json,itertools
from fractions import Fraction
import numpy as np
def check(path):
    d=json.load(open(path)); w,k,s=d['w'],d['k'],d['s']; n=w+k; E=s**n; M=E//s
    pw=[s**(n-1-i) for i in range(n)]; dig=np.array([[(e//p)%s for p in pw] for e in range(E)]) if E<70000 else None
    G=[]
    for p in itertools.permutations(range(s)):
        q=np.array(p)[dig]; G+=[q@np.array(pw),q[:,::-1]@np.array(pw)]
    load=np.zeros(E,dtype=object); tot=0
    base=np.zeros(E,dtype=object)
    for es,q in d['walks']:
        assert q>0
        deg={}; adj={}
        for e in es:
            a,b=e//s,e%M; deg[a]=deg.get(a,0)+1; deg[b]=deg.get(b,0)-1; adj.setdefault(a,set()).add(b); adj.setdefault(b,set()).add(a)
            base[e]+=q
        assert not any(deg.values()),'not closed'
        st=[es[0]//s]; seen=set(st)
        while st:
            for t in adj[st.pop()]:
                if t not in seen: seen.add(t); st.append(t)
        assert seen==set(adj),'not connected'
        tot+=q*(-(-len(es)//w))
    for g in G:
        assert len(set(g.tolist()))==E
        load[g]+=base            # each g is a bijection on (w+k)-mers that maps closed walks to closed walks
    mx=max(max(load),len(G)*10**9)   # load is in units of 1e-9/|G|
    b=Fraction(tot*len(G),mx); return (w,k,s),float(b),-(-b.numerator//b.denominator),len(d['walks'])
if __name__=='__main__':
    for p in sys.argv[1:]: r=check(p); print(r[0],'certified',round(r[1],4),'->',r[2],'charges at least;',r[3],'walks',flush=True)
