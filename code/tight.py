"""Conjecture 1 cells (k=1 mod w): find a scheme meeting the bound g exactly. usage: w k s tl workers"""
import sys,json,os,eqsat
from bounds import g_count
w,k,s,tl,wk=map(int,sys.argv[1:6])
st,c,f,t=eqsat.run(w,k,s,0,tl,wk)   # a=0 designates (1,)*n, which is not a Lyndon word of length n, so no exception is made
print((w,k,s),st,'charged',c,'g',g_count(w,k,s),round(t,1),'s',flush=True)
if f: json.dump(f,open(f"{os.path.dirname(os.path.abspath(__file__))}/../.cache/sols/w{w}-k{k}-s{s}-{c}.json",'w'))
