"""Offline verification. Python >=3.10 with assertions on, 64-bit Rust 2021."""
from pathlib import Path
from hashlib import sha256
import argparse,os,sys,tempfile,subprocess as sp
if not __debug__:raise RuntimeError("Assertions required")
root=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--quick',action='store_true',help='omit all weight-four distance sweeps')
p.add_argument('--workers',type=int,default=3)
args=p.parse_args()
assert 1<=args.workers<=9
for line in (root/'SHA256SUMS').read_text().splitlines():
    h,f=line.split('  ',1)
    assert sha256((root/f).read_bytes()).hexdigest()==h,f
print('PASS SHA256SUMS',flush=True)

def run(*cmd):
    return sp.check_output(cmd,cwd=root,encoding="utf-8").strip().splitlines()
def match(log,cmd,unordered=False):
    got=run(*cmd)
    expected=(root/log).read_text(encoding="utf-8").strip().splitlines()
    if unordered:got.sort();expected.sort()
    if got!=expected:raise ValueError((log,got,expected))
    print('PASS',log,flush=True)
py=[sys.executable,'-B']
match('logs/verify.log',py+['verify.py'])
match('parent/parent.log',py+['parent/parent.py'])
match('logs/mask.log',py+['proof/mask_audit.py'])
print(*run(*py,'proof/residues.py'),flush=True)
match('logs/splits.log',py+['proof/splits.py'])
match('logs/classify.log',py+['proof/classify.py'])
with tempfile.TemporaryDirectory(dir=root) as temp:
    def build(path):
        target=Path(temp)/(Path(path).stem+('.exe' if os.name=='nt' else ''))
        run('rustc','--edition=2021','-O','-C','overflow-checks=yes',path,'-o',str(target))
        return str(target)
    rust=build('proof/rust/masks.rs')
    match('proof/rust/masks.log',[rust])
    match('proof/rust/all-splits.log',[rust,'--all-splits'])
    # Compare the entire Python and Rust rank histograms.
    def hist(f):
        out=[]
        for line in (root/f).read_text().splitlines():
            xs=line.split()
            if len(xs)==5 and all(x.isdecimal() for x in xs):out.append(tuple(map(int,xs)))
        assert sum(x[-1] for x in out)==2**20
        return sorted(out)
    assert hist('logs/classify.log')==hist('proof/rust/masks.log')
    print('PASS all rank strata agree',flush=True)
    match('logs/pairs.log',[build('proof/pairs.rs'),'seven/H155.txt','seven/H163.txt'])
    match('logs/ordered.log',[build('proof/ordered.rs')])
    if not args.quick:
        match('logs/nine.log',[build('distance.rs'),str(args.workers)],True)
    else: print('SKIPPED distance bounds',flush=True)
print('QUICK PASS' if args.quick else 'FULL PASS',flush=True)
