import math
from fractions import Fraction
def mob(n):
    r=1;p=2
    while n>1:
        if n%p==0:
            n//=p
            if n%p==0:return 0
            r=-r
        p+=1
    return r
def aper(n,s): return sum(mob(d)*s**(n//d) for d in range(1,n+1) if n%d==0)//n
def g_count(w,k,s): return sum(aper(d,s)*math.ceil(d/w) for d in range(1,w+k+1) if (w+k)%d==0)
def excess(w,k,s):
    n=w+k; r=(n-1)%w+1
    return 0 if r==1 else math.comb(s,2)*((n-1)//(w-r+2))
def old_bound(w,k,s):
    b=Fraction(g_count(w,k,s),s**(w+k)); kk=k
    while kk%w!=1%w: kk+=1
    return math.ceil(max(b,Fraction(g_count(w,kk,s),s**(w+kk)))*s**(w+k))
def new_bound(w,k,s): return max(old_bound(w,k,s),g_count(w,k,s)+excess(w,k,s))
