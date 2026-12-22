"""Check that results/record_table.csv agrees with the schemes and certificates in this repository, and that the two
bounds with a closed formula are what bounds.py computes. Uses no solver. usage: check_table.py"""
import csv,glob,gzip,json,os,re,sys
import numpy as np
from bounds import old_bound,new_bound
import lpcheck
ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')
def charged(f,w,k,s):
    """charged (w+k)-mers of a scheme, or None if it is not a forward scheme"""
    f=np.array(json.load(gzip.open(f) if f.endswith('.gz') else open(f))); M=s**(w+k-1); e=np.arange(M*s)
    assert len(f)==M and f.min()>=0 and f.max()<w
    a,b=f[e//s],f[e%M]+1
    return None if (b<a).any() else int((a!=b).sum())
def main():
    bad=0
    def need(ok,*msg):
        nonlocal bad
        if not ok: bad+=1; print('PROBLEM',*msg)
    rows={tuple(int(r[c]) for c in('w','k','sigma')):r for r in csv.DictReader(open(os.path.join(ROOT,'results','record_table.csv')))}
    num=lambda x:int(x) if x else None
    for c,r in rows.items():
        need(num(r['kille_bound'])==old_bound(*c),c,'published bound'); need(num(r['chain_bound'])==new_bound(*c),c,'first new bound')
        up=[num(r[x]) for x in('published_best','this_work_scheme') if r[x]]; b=num(r['best_known'])
        lo=max(num(r[x]) or 0 for x in('solver_bound','kille_bound','chain_bound','cycle_splitting_bound','exact_search_bound'))
        need(b==(min(up) if up else None),c,'best_known'); need(num(r['best_lower'])==lo,c,'best_lower')
        need((r['status_now']=='optimal')==(b==lo),c,'status_now')
    S=sorted(glob.glob(os.path.join(ROOT,'schemes','*.json*')))
    for p in S:
        w,k,s,t=map(int,re.findall(r'\d+',os.path.basename(p))); n=charged(p,w,k,s)
        need(n==t==num(rows[w,k,s]['this_work_scheme']),os.path.basename(p),'scheme count',n)
    W=sorted(glob.glob(os.path.join(ROOT,'certificates','walks-*.json')))
    for p in W:
        c,_,b,_=lpcheck.check(p); need(b==num(rows[c]['cycle_splitting_bound']),c,'cycle-splitting bound',b)
    print(len(rows),'table rows,',len(S),'schemes and',len(W),'walk certificates checked;',bad,'problems'); return bad
if __name__=='__main__': sys.exit(1 if main() else 0)
