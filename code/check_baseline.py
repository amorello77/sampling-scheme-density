"""Compare the 'published' columns of results/record_table.csv with the authors' Gurobi logs.
Many of their runs were stopped before Gurobi printed a summary, so the last incumbent and bound come from the node log.
usage: check_baseline.py path/to/sampling-scheme-analysis"""
import csv,math,os,re,sys
ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')
def read_log(t):
    """status, best scheme, solver bound rounded up (None where the log has no such number)"""
    st='optimal' if 'Optimal solution found' in t else 'time limit' if 'Time limit' in t else 'run ended early'
    m=re.findall(r'Best objective (\S+), best bound (\S+),',t) or re.findall(r'\s([\d.]+)\s+([\d.]+)\s+[\d.]+%',t)
    return (st,round(float(m[-1][0])),math.ceil(float(m[-1][1])-1e-4)) if m else (st,None,None)
def main(up):
    n=bad=0; num=lambda x:int(x) if x else None
    for r in csv.DictReader(open(os.path.join(ROOT,'results','record_table.csv'))):
        p=os.path.join(up,'fwd','logs',f"w{r['w']}-k{r['k']}-s{r['sigma']}.log")
        got=read_log(open(p).read()) if os.path.exists(p) else ('no published run',None,None)
        exp=(r['published_status'],num(r['published_best']),num(r['solver_bound'])); n+=1
        if got!=exp: bad+=1; print('DIFFERS w=%s k=%s sigma=%s'%(r['w'],r['k'],r['sigma']),'table',exp,'log',got)
    print(n,'rows compared with the logs,',bad,'differ'); return bad
if __name__=='__main__': sys.exit(1 if main(sys.argv[1]) else 0)
