"""Check matrices, contribution ranks and logical witnesses. Run with assertions on."""
from pathlib import Path
import json,re,hashlib
from itertools import combinations
from functools import reduce
from operator import xor
assert __debug__
root=Path(__file__).resolve().parent
digests=json.loads((root/'seven/matrices.json').read_text())
def rank(rows):
    basis={}
    for v in rows:
        while v:
            i=v.bit_length()
            if i not in basis:
                basis[i]=v
                break
            v^=basis[i]
    return len(basis)


for folder,n in [('seven',i) for i in [146,149,153,155,157,161,163]] + [('parent',i) for i in [255,155,163]]:
    r=41 if n==146 else 42
    k=n-r
    cr=179 if n==255 else n-1
    raw=(root/folder/f'H{n}.txt').read_bytes()
    if folder=='seven':
        assert hashlib.sha256(raw).hexdigest()==digests[str(n)]['sha256']
    H=raw.decode('ascii').splitlines()
    assert len(H)==r and all(re.fullmatch('[01]{%d}[|][01]{%d}'%(n,n),v) for v in H)
    xz=[tuple(int(z,2) for z in h.split('|')) for h in H]
    packed=[(x<<n)|z for x,z in xz]
    assert rank(packed)==r
    def syndrome(x,z):
        return sum(((((a&z)^(b&x)).bit_count()&1)<<j) for j,(a,b) in enumerate(xz))
    assert all(syndrome(x,z)==0 for x,z in xz)
    contrib=[]
    for i in range(n):
        v=0
        for a,b in combinations(H,2):
            v=(v<<1) | ((int(a[i])*int(b[i+n+1]))^(int(a[i+n+1])*int(b[i])))
        contrib.append(v)
    assert reduce(xor,contrib)==0 and rank(contrib)==cr
    print(folder,n,'k',k,'checked','rank',r,'commuting','contribution rank',cr,flush=True)
    words=(root/folder/f'{n}.logical').read_text(encoding='ascii').strip().split()
    assert len(words)==8 and all(re.fullmatch('[XYZ][0-9]+',w) for w in words)
    def translate(seq):
        x=z=0
        for w in seq:
            i=int(w[1:])
            assert 0<=i<n
            b=1<<(n-i-1)
            assert (x|z)&b==0
            if w[0] in 'XY':x|=b
            if w[0] in 'YZ':z|=b
        return x,z
    x,z=translate(words)
    assert (x|z).bit_count()==8 and syndrome(x,z)==0 and rank(packed+[(x<<n)|z])==r+1
    splits=set()
    for tail in combinations(words[1:],3):
        left=[words[0],*tail]
        right=[w for w in words if w not in left]
        u=syndrome(*translate(left))
        assert u!=0 and u==syndrome(*translate(right))
        splits.add(u)
    assert len(splits)==35
    print('  logical',*words,'35 distinct matching 4+4 syndromes',flush=True)
print('PASS')
