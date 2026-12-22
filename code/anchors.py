"""Structured starting schemes. For each window x of length l=w+k-1, b(x) = start of the best suffix of x under the order:
first letter smaller is better; from the second letter on, larger is better; a suffix that ends while equal to the other loses.
Schemes from b: 'clamp' f = min(b, w-1); 'mod' f = b mod w (mod-sampling style; meant for k = 1 mod w); 'modfix' = 'mod' made
forward by repair() (raise f where the forward rule fails).
Neither is assumed forward: the count below reports forward violations, and only violation-free schemes are used.
usage: anchors.py w k s   (prints charged and violations for both; saves violation-free ones to ../.cache/sols)"""
import sys,os,json
import numpy as np, numba as nb
@nb.njit(cache=True)
def best_suffix(l,s):
    M=s**l; out=np.zeros(M,np.int64); x=np.zeros(l,np.int64)
    for u in range(M):
        t=u
        for i in range(l-1,-1,-1):
            x[i]=t%s; t//=s
        b=0
        for i in range(1,l):
            j=0; better=False
            while True:
                if i+j>=l: break                      # suffix i ran out first: it loses
                if x[i+j]!=x[b+j]:
                    better=(x[i+j]<x[b+j]) if j==0 else (x[i+j]>x[b+j]); break
                j+=1
            if better: b=i
        out[u]=b
    return out
@nb.njit(cache=True)
def score(f,s):
    M=f.shape[0]; ch=0; bad=0
    for e in range(M*s):
        a=f[e//s]; c=f[e%M]+1
        ch+=a!=c; bad+=c<a
    return ch,bad
@nb.njit(cache=True)
def repair(f,s):
    """Make f forward by raising: while some edge u->v has f[v] < f[u]-1, set f[v] = f[u]-1. Values only rise and stay
    below w, so this ends. Returns the number of windows changed."""
    M=f.shape[0]; ch=0; again=True
    while again:
        again=False
        for e in range(M*s):
            u=e//s; v=e%M
            if f[v]<f[u]-1: f[v]=f[u]-1; ch+=1; again=True
    return ch
if __name__=='__main__':
    w,k,s=map(int,sys.argv[1:4]); C=os.path.dirname(os.path.abspath(__file__))+'/../.cache/sols/'
    b=best_suffix(w+k-1,s)
    fm=b%w; fx=fm.copy(); nfix=repair(fx,s); print('modfix raised',nfix,'windows',flush=True)
    for name,f in (('clamp',np.minimum(b,w-1)),('mod',fm),('modfix',fx)):
        ch,bad=score(f,s); print((w,k,s),name,'charged',ch,'violations',bad,flush=True)
        if bad==0: json.dump(list(map(int,f)),open(C+f'w{w}-k{k}-s{s}-{ch}.json','w'))
