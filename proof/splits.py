"""Direct checks across all 255 hyperplanes. Python 3.10+."""
assert __debug__
from collections import Counter
from itertools import combinations, combinations_with_replacement


def reduce_row(x, pivots):
    while x and x.bit_length() in pivots:
        x ^= pivots[x.bit_length()]
    return x


def basis(rows):
    pivots = {}
    for row in rows:
        r = reduce_row(row, pivots)
        if r:
            pivots[r.bit_length()] = r
    return pivots


def orthogonal(rows):
    pivots = basis(rows)
    for j in range(1, 256):
        if j in pivots:
            continue
        r = 1 << (j - 1)
        for k in sorted(pivots):
            if dot(r, pivots[k]):
                r |= 1 << (k - 1)
        yield r


def dot(x, y):
    return (x & y).bit_count() % 2


def span(rows):
    out = [0]
    for row in rows:
        out += [x ^ row for x in out]
    return out


power = [1]
for _ in range(254):
    p = power[-1]
    power.append((p << 1) ^ (0x11d if p & 128 else 0))
assert len(set(power)) == 255
trace = []
for j in range(255):
    t = 0
    for k in range(8):
        t ^= power[(j << k) % 255]
    assert t in (0, 1)
    trace.append(t)


def evaluate(a, j):
    return sum(trace[(a * i + j) % 255] << i for i in range(255))


one = (1 << 255) - 1
D = [evaluate(a, j) for a in (-1, -3) for j in range(8)]
U = [evaluate(95, j) for j in range(8)]
A0 = D + [one] + U
products = list(basis(x & y for x, y in combinations_with_replacement(A0, 2)).values())
R0 = list(orthogonal(products))
assert len(products) == 155 and len(R0) == 100
assert all(x.bit_count() % 4 == 0 for x in R0)
assert all(dot(x, y) == 0 for x, y in combinations(R0, 2))

# Larger ambient set of masks, imposing only D by D moment constraints.
inputs = orthogonal(x & y for x, y in combinations_with_replacement(D, 2))
forms = basis(sum(dot(x & y, r) << (8*i + j)
                  for i, x in enumerate(U) for j, y in enumerate(U))
              for r in inputs)
ranks = Counter(len(basis((h >> (8*i)) & 255 for i in range(8)))
                for h in span(forms.values()))
assert set(ranks) <= {0, 6, 8}
print("D by D constraints alone, distinct U-form ranks", ranks)

saved = []
for j in range(255):
    e = evaluate(5, j)
    a = next(i for i in range(8) if dot(U[i], e))
    u = U[a]
    K = [v ^ (u if dot(v, e) else 0) for v in U if v != u]
    if K == U[1:]:
        saved.append(j)
    A = A0 + [e]
    assert len(basis(products + [x & e for x in A0])) == 180
    assert len(basis(x & d for x in A for d in D)) == 160
    S = [(d, 0) for d in D] + [(0, d) for d in D]
    for block in ([one, u, e], K):
        S.extend(zip(block, block[1:] + [block[0] ^ block[1]]))
    checks = [(x & v) ^ (z & w) for (x, z), (w, v) in combinations(S, 2)]
    assert all(not (x.bit_count() & 1) for x in checks)
    assert len(basis(checks)) == 179
assert len(saved) == 1
print("255 hyperplanes, ranks A*A 180, D*A 160, explicit puncture checks 179")
print("Table 1 exponent of c =", saved[0])

A = A0 + [evaluate(5, saved[0])]
y = sum(1 << (i - 1) for i in [10, 58, 93, 95, 117, 118, 136, 155])
assert all(not dot(y, x) for x in A)
for n, m in [(155, 0x700e04b52c1fd93f9e861088a788b5f3ed78e98674a871ffffdf7ffdff7ffe7f),
             (163, 0x6eb142ff54624d16e7aff1bb265791a58df75ac3df0de7aeffdf7fbdfe7f7e1f)]:
    assert m.bit_count() == n and m <= one and m & y == y
    assert all(dot(x & m, z) == dot(x, z) for x in A for z in A)
    assert len(basis([x & m for x in A] + [y])) == 27
    print(n, "mask, Gram, support and rank 27 checked")
