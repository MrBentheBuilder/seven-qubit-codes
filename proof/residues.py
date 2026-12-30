"""Small modular arithmetic checks in the proof. No search over masks."""
assert __debug__
def orbit(i):
    return {(i<<j)%255 for j in range(8)}
P={0}|orbit(-1)|orbit(-3)|orbit(-5)
J=orbit(5)
T={(x+y)%255 for x in P for y in P}
Q=set(range(255))-T
assert len(P)==25 and len(T)==155 and len(J)==8
assert Q.isdisjoint({-a%255 for a in Q})
assert 5 in Q
for a,b in [(-1,10),(-3,10),(-5,40)]:
    for j in range(8):
        t=((a+b)<<j)%255
        assert t in Q and {x for x in P if (t-x)%255 in J}=={(a<<j)%255}
assert orbit(95)==orbit(-5)
D=orbit(-1)|orbit(-3)
moments={(x+y)%255 for x in D for y in D}
assert -5%255 in moments
assert [j for j in range(8) if -5*(1+(1<<j))%255 not in moments]==[3,4,5]
print("PASS orbit sums, coefficient isolation, trace moments and disjointness")
