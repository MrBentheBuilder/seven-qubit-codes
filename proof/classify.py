"""Check direct retention of coordinates of the Galindo et al. 255-qubit family.
Python 3.10+, no dependencies. Run with assertions enabled.
All bit vectors use integer bit j (LSB = 0) for coordinate j+1 in the paper.
"""
from collections import Counter
from functools import reduce
from operator import xor
assert __debug__
N = 255
FULL = (1 << N) - 1
# The two masks were obtained by sampling the kernel of componentwise
# products of C2-perp rows, requiring the Table 2 support to be kept.
MASKS = {
    155: 0x700e04b52c1fd93f9e861088a788b5f3ed78e98674a871ffffdf7ffdff7ffe7f,
    163: 0x6eb142ff54624d16e7aff1bb265791a58df75ac3df0de7aeffdf7fbdfe7f7e1f,
}
Y = sum(1 << (i - 1) for i in (10, 58, 93, 95, 117, 118, 136, 155))

def dot(x,y):
    return (x & y).bit_count() & 1

def echelon(rows):
    piv = {}
    for x in rows:
        while x:
            i = x.bit_length() - 1
            if i not in piv:
                piv[i] = x
                break
            x ^= piv[i]
    return piv

def rank(rows):
    return len(echelon(rows))

def kernel(rows):
    piv = echelon(rows)
    assert all(i < N for i in piv)
    out = []
    for i in range(N):
        if i not in piv:
            x = 1 << i
            for j in sorted(piv):
                x |= dot(piv[j],x) << j
            out.append(x)
    assert len(out) + len(piv) == N
    assert rank(out) == len(out)
    assert all(not dot(r,x) for r in piv.values() for x in out)
    return out

# Sections 4.1, 4.2 and 4.5. Construct the actual trace bases directly.
p = [1]
for _ in range(N):
    a = p[-1] << 1
    p.append(a if a < 256 else a ^ 0x11d)
assert p[-1] == 1 and len(set(p)) == N
def orbit(b):
    return sorted({(b << i) % N for i in range(8)})
def trace_basis(b):
    s = len(orbit(b))
    def tr(i):
        a = reduce(xor,(p[(i << h) % N] for h in range(s)))
        assert a in (0,1)
        return a
    return [sum(tr(b*i+j*(N//((1<<s)-1))) << i for i in range(N))
            for j in range(s)]

C1, C2 = [], []
for b in range(N):
    if b != orbit(b)[0] or b in (1,3):
        continue
    rows = trace_basis(b)
    if b in (0,5):
        C1.extend(rows)
    elif b == 95:
        C1.extend(rows[:1])
        C2.extend(rows[1:])
    else:
        C2.extend(rows)
C = C1 + C2
assert (len(C1),len(C2),rank(C)) == (10,229,239)
D = kernel(C)
A = kernel(C2)
assert (len(D),len(A)) == (16,26)
assert not any(dot(d,a) for d in D for a in A)
V = []
for v in A:
    if rank(D + V + [v]) > len(D) + len(V):
        V.append(v)
assert len(V) == 10
assert Y.bit_count() == 8 and not any(dot(Y,a) for a in A)
print('C1, C2, C, D, A dimensions',len(C1),len(C2),len(C),len(D),len(A))
for n,m in MASKS.items():
    assert 0 <= m <= FULL and m.bit_count() == n
    assert (m & Y) == Y
    assert all(not dot(a & b, FULL ^ m) for a in A for b in A)
    assert rank([x & m for x in A] + [Y]) == 27
    print('retention PASS',n,n-42,8,hex(m))

# Masks in B are necessary, not sufficient, for general retention.
B = kernel(d & a for d in D for a in A)
R = kernel(a & b for a in A for b in A)
assert (len(B),len(R)) == (95,75)
assert rank(B+R) == 95
assert all(r.bit_count() % 4 == 0 for r in R)
assert all(not dot(b,r) for b in B for r in R)
T = []
for b in B:
    if rank(R + T + [b]) > len(R) + len(T):
        T.append(b)
assert len(T) == 20
print('necessary mask space, Gram kernel and quotient dimensions',len(B),len(R),len(T))

def gram(x):
    return [sum(dot(v & x,w)<<i for i,w in enumerate(V)) for v in V]
G = gram(FULL)
assert rank(G) == 3
P = [gram(x) for x in T]
assert rank(sum(r << (10*i) for i,r in enumerate(rows)) for rows in P) == 20
counts = Counter()
m = 0
H = [0]*10
survivors=[]
residues=Counter()
for i in range(1<<20):
    if i:
        j = (i & -i).bit_length() - 1
        m ^= T[j]
        H = [x ^ y for x,y in zip(H,P[j])]
    residue = m.bit_count() % 4
    residues[residue] += 1
    K = [x ^ y for x,y in zip(H,G)]
    a,b,c = rank(H),rank(K),rank(H+G)
    counts[residue,a,b,c] += 1
    if 1 not in (10-c, c-a, c-b):
        survivors.append((residue,a,b,c))
        assert H==G or not any(H)
print('weight mod 4, rank H, rank(H+G), stacked rank, count')
for key,count in sorted(counts.items()):
    print(*key,count)
print('class counts by residue',sorted(residues.items()))
print('surviving classes',sorted(survivors))
assert sorted(survivors)==[(0,0,3,3),(3,3,0,3)]
print('PASS')
