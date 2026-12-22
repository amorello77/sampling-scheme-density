"""Brute-force check of the third bound (no solver, no linear program).
n=w+k, d divides n, d<=k-1. Two ways to split ALL n-mers over s letters into closed walks:
  rotation: x[t+n]=x[t]   (the usual cycles)
  twisted : the walk continues a window z so that x[t+n-d]=x[t] if the two letters agree, else the two letters are swapped from then on
            (only for windows where every residue class mod d uses at most two letters).
Family of a window: for each residue class mod d the number of circular runs; P = half the total number of runs above 1.
Checks: the twisted map is a permutation that keeps the family; both splits use each window once; then
gain = sum over families with P<=2 of (sum of ceil(length/w), twisted) - (same, rotation), against the closed formula
  s^d (s-1)/2 * (1 + (d-1)(s-1)(n/d-1)/2).
usage: s nmax"""
import sys,math,itertools
from collections import defaultdict
def twisted_next(z,n,d):
    a,b=z[0],z[n-d]; c=z[d] if d<n-d else None
    # window z=x1..xn ; we need x[n+1], in class of position 1 mod d (d|n): x[n+1] relates to x[d+1] by the class's twist a<->b
    x=z[d]
    if a!=b: x=b if x==a else a if x==b else x
    return z[1:]+(x,)
def fam(z,d):
    h=len(z)//d; out=[]
    for i in range(d):
        y=z[i::d]; r=sum(y[j]!=y[j-1] for j in range(h)); out.append(0 if r==0 else r); 
    return out
def cyc_sum(S,step,w):
    left=set(S); tot=0; lens=defaultdict(int)
    while left:
        z=next(iter(left)); L=0; y=z
        while True:
            left.discard(y); L+=1; y=step(y)
            if y==z: break
            assert y in left,'not a permutation of the family'
        tot+=-(-L//w); lens[L]+=1
    return tot,dict(lens)
def test(w,k,s,d):
    n=w+k; h=n//d; A=[]
    for z in itertools.product(range(s),repeat=n):
        f=fam(z,d)
        if sum(f)<=4 and max(f)<=2 and sum(f)>0: A.append(z)     # P=1 or P=2 with two different classes
    a,la=cyc_sum(A,lambda z:z[1:]+z[:1],w); b,lb=cyc_sum(A,lambda z:twisted_next(z,n,d),w)
    form=s**d*(s-1)*(2+(d-1)*(s-1)*(h-1))/4
    return b-a,form,len(A),la,lb
if __name__=='__main__':
    s,nm=int(sys.argv[1]),int(sys.argv[2]); bad=0; cnt=0
    for n in range(4,nm+1):
        for d in range(1,n):
            if n%d or n//d<2: continue
            for k in range(d+1,n//2+1):
                w=n-k
                g,form,N,la,lb=test(w,k,s,d); cnt+=1; ok=g>=form-1e-9; bad+=not ok
                print((w,k,s),'d',d,'gain',g,'formula',form,'' if g==form else 'MORE' if ok else 'LESS',lb if n<=10 else '',flush=True)
    print('cases',cnt,'below formula',bad)
