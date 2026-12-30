"""Build an explicit member of the Galindo et al. Table 1 family over F_2.
Python >=3.10. By default existing files must agree. Use --write to emit missing files.
"""
from pathlib import Path
from hashlib import sha256
from functools import reduce
from operator import xor
import sys
if not __debug__:
    raise RuntimeError("Assertions required")
OUT = Path(__file__).resolve().parent
N = 255
ALL = (1 << N) - 1
KEEP = {
    255: ALL,
    155: 0x700e04b52c1fd93f9e861088a788b5f3ed78e98674a871ffffdf7ffdff7ffe7f,
    163: 0x6eb142ff54624d16e7aff1bb265791a58df75ac3df0de7aeffdf7fbdfe7f7e1f,
}
Y = sum(1 << (i - 1) for i in [10,58,93,95,117,118,136,155])

def dot(a,b):
    return (a & b).bit_count() % 2

def rank(rows):
    rows = list(rows)
    size = 0
    while any(rows):
        p = max(rows)
        rows = [min(x, x ^ p) for x in rows]
        size += 1
    return size

def lin(bits, rows):
    return reduce(xor, (x for i,x in enumerate(rows) if bits >> i & 1), 0)

def powers():
    a = 1
    for i in range(N):
        yield a
        a *= 2
        if a >= 256:
            a ^= 0x11d
    assert a == 1

E = list(powers())
assert len(set(E)) == N
TR = [reduce(xor, (E[(i * (1 << j)) % N] for j in range(8))) for i in range(N)]
assert set(TR) == {0,1}

def ev(b):
    return [sum(TR[(j + b*i) % N] << i for i in range(N)) for j in range(8)]

# C's parity checks at -1 and -3, plus C2's at 0 and -5.
D = ev(-1) + ev(-3)
L = ev(95)  # the orbit of -5
K = ev(5)
extra, = [v for i in range(256) if (v := lin(i,K))
          and [dot(v,x) for x in L] == [1,0,0,0,0,0,0,0]]
V = [ALL,L[0],extra] + L[1:]
A = D + V
G1 = [ALL] + K + [L[0]]
assert rank(D) == 16 and rank(A) == 26
assert all(not dot(x,y) for x in D for y in A+G1)
gram = [sum(dot(x,y) << i for i,y in enumerate(V)) for x in V]
assert gram == [1,4,2] + [0]*7

# Row-vector action of X = diag(companion(x^3+x+1), companion(x^7+x+1)).
X = [2,4,3] + [1 << (i+1) for i in range(3,9)] + [24]
F = [lin(r,V) for r in X]
assert rank(X) == rank(r ^ (1<<i) for i,r in enumerate(X)) == 10
assert all(dot(V[i],F[j]) == dot(F[i],V[j]) for i in range(10) for j in range(10))
S = [(v,0) for v in D] + [(0,v) for v in D] + list(zip(V,F))
assert len(S) == 42

def pack(x,z):
    return x | (z << N)

def site_order(v):
    return [i for i in range(N) if (v >> i) & 1]

def output(name,data):
    f = OUT/name
    raw = data.encode("ascii")
    if "--write" in sys.argv and not f.exists():
        f.write_bytes(raw)
    assert f.read_bytes() == raw, name
    print(name, sha256(raw).hexdigest())

for n,m in KEEP.items():
    assert 0 < m <= ALL and m.bit_count() == n and m & Y == Y
    assert all(dot(a & m,b) == dot(a,b) for a in A for b in A)
    assert rank([x & m for x in A] + [Y]) == 27
    assert not any(dot(x,Y) for x in A)
    H = [(x&m,z&m) for x,z in S]
    assert all(dot(x,b)==dot(z,a) for x,z in H for a,b in H)
    h = [pack(x,z) for x,z in H]
    assert rank(h) == 42 and rank(h+[pack(Y,0)]) == 43 and Y.bit_count()==8
    assert all(not dot(Y,z) for x,z in H)
    sites = site_order(m)
    def text(v):
        return "".join(str((v >> i) & 1) for i in sites)
    output(f"H{n}.txt","".join(text(x)+"|"+text(z)+"\n" for x,z in H))
    output(f"{n}.logical"," ".join("X"+str(sites.index(i)) for i in site_order(Y))+"\n")
    print("n", n, "k", n-42, "rank 42, commuting, augmented rank 43, logical weight 8")

# Let P=G1 V^t and Q=G1 F^t. Solve A1 P = Q for Def. 3.5.
P = [sum(dot(g,v)<<i for i,v in enumerate(V)) for g in G1]
Q = [sum(dot(g,f)<<i for i,f in enumerate(F)) for g in G1]
assert rank(P) == rank(Q) == 10
look = {lin(i,P):i for i in range(1<<10)}
A1 = [look[q] for q in Q]
assert rank(A1) == rank(a^(1<<i) for i,a in enumerate(A1)) == 10
mixed = [(g,lin(a,G1)) for a,g in zip(A1,G1)]
assert all(dot(a,z)==dot(b,x) for a,b in mixed for x,z in S)
print("A1 in Table 1 G1 basis, first column on left")
for a in A1:
    print("".join(str(a>>j&1) for j in range(10)))

# Cyclic zero checks. Binary components of each field-valued check
# belong to D for exponents -1..-4 and A for 0..-6.
for checks,exps in [(D,range(1,5)), (A,range(7))]:
    for exponent in exps:
        for j in range(8):
            row = sum(((E[(-i*exponent)%N] >> j)&1) << i for i in range(N))
            assert rank(checks+[row]) == len(checks)
print("PASS consecutive field checks for C, C2")

# Ensure that neither transcript evidence nor projected commutation
# survives a simple negative control.
for n in (155,163):
    m = KEEP[n]
    i = (m & -m).bit_length()-1
    altered = m ^ (1<<i)
    assert any(dot(x & altered,b) != dot(z & altered,a) for x,z in S for a,b in S)
    assert any(dot(Y ^ (1<<i),z) for x,z in S)
    print("negative controls PASS",n)

