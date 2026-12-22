"""Run every check in this repository. Exits with an error if any fails.
usage: python verify.py [--full]
Without --full: schemes, table, walk certificates, first bound, third bound (under a minute; needs a C++ compiler and numpy).
With --full: also re-proves the 343 + 687 conflict groups behind the k = 3 results (about 2 minutes more; needs requirements.txt)."""
import glob,gzip,os,re,subprocess,sys,tempfile
ROOT=os.path.dirname(os.path.abspath(__file__)); os.chdir(ROOT); failed=[]
def run(name,cmd,ok,stdin=None):
    """ok(output) decides, together with the exit code"""
    r=subprocess.run(cmd,stdin=stdin,capture_output=True,text=True); good=r.returncode==0 and ok(r.stdout)
    print('PASS' if good else 'FAIL',name,flush=True)
    if not good: failed.append(name); print(r.stdout+r.stderr)
py=[sys.executable]
with tempfile.TemporaryDirectory() as t:
    exe=os.path.join(t,'recheck'); subprocess.run([os.environ.get('CXX','g++'),'-O2','-o',exe,'code/recheck.cpp'],check=True)
    for p in sorted(glob.glob('schemes/*.json*')):
        w,k,s,c=re.findall(r'\d+',os.path.basename(p))
        # the checker reads a real file, so unpack a compressed scheme first
        if p.endswith('.gz'):
            q=os.path.join(t,'scheme.json'); open(q,'wb').write(gzip.open(p).read())
        else: q=p
        with open(q) as f: run('scheme '+os.path.basename(p),[exe,w,k,s],lambda o:f'charged={c}/' in o and 'forward_violations=0 ' in o,f)
run('table, schemes and walk certificates agree',py+['code/check_table.py'],lambda o:'; 0 problems' in o)
run('first bound: 109 pairs (w, k)',py+['code/verify_chain.py'],lambda o:'cells 109 lemma holds in 109' in o)
run('third bound: k = 3, odd w from 5 to 37',py+['code/twist_big.py','2','2','8','40','3'],lambda o:o.count(' ok')==17 and 'DIFF' not in o)
if '--full' in sys.argv:
    for w,k,t,n in((5,3,75,343),(6,3,126,687)):
        run(f'conflict groups: w={w} k={k} needs at least {t}',py+['code/verify_confl.py',str(w),str(k),'2',f'certificates/conflicts-w{w}-k{k}-s2-{t}.json'],
            lambda o:f'conflicts {n} re-proved {n}' in o and f'charges >= {t} ' in o)
print('ALL CHECKS PASSED' if not failed else f'{len(failed)} FAILED'); sys.exit(bool(failed))
