"""Third bound for larger n without listing all words: enumerate only the family A directly.
Binary or s letters, d | n: words whose d residue classes are each constant or one circular block a^i b^(h-i) of two letters,
at most two classes non-constant (total runs <= 4), not all constant. Gain = sum ceil(L/w) over twisted cycles minus over rotation cycles.
usage: s d nmin nmax k"""
import sys,itertools
from verify_factor import twisted_next,cyc_sum
def class_words(h,s):
    out=set((a,)*h for a in range(s))
    for a in range(s):
        for b in range(s):
            if a!=b:
                for i in range(1,h):
                    base=(a,)*i+(b,)*(h-i)
                    for r in range(h): out.add(base[r:]+base[:r])
    return out
def family(n,d,s):
    h=n//d; C=class_words(h,s); const=[c for c in C if len(set(c))==1]; non=[c for c in C if len(set(c))>1]; A=set()
    for pick in itertools.combinations(range(d),2) if d>1 else [(0,)]:
        for nc in itertools.product(non,repeat=len(pick)) if True else []:
            pass
    # build all assignments with 1 or 2 non-constant classes
    for m in (1,2):
        if m>d: continue
        for pos in itertools.combinations(range(d),m):
            for ncs in itertools.product(non,repeat=m):
                for cs in itertools.product(const,repeat=d-m):
                    cl=[None]*d; it=iter(cs)
                    for p,c in zip(pos,ncs): cl[p]=c
                    for i in range(d):
                        if cl[i] is None: cl[i]=next(it)
                    A.add(tuple(cl[t%d][t//d] for t in range(n)))
    return A
if __name__=='__main__':
    s,d,n0,n1,k=map(int,sys.argv[1:6])
    for n in range(n0,n1+1):
        if n%d: continue
        w=n-k; h=n//d; A=family(n,d,s)
        a,_=cyc_sum(A,lambda z:z[1:]+z[:1],w); b,lb=cyc_sum(A,lambda z:twisted_next(z,n,d),w)
        form=s**d*(s-1)*(2+(d-1)*(s-1)*(h-1))/4
        print((w,k,s),'d',d,'family size',len(A),'gain',b-a,'formula',form,'ok' if b-a==form else 'DIFF',flush=True)
