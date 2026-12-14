"""A direct solution of the last l=1 incidence check in HOLE.md, mod 11."""
from collections import Counter
from itertools import combinations
from math import comb

p = 11
# At M = 19 the only possible positive frequency with nonzero first
# marginal is 10. HOLE, section 1, forces the moment below to vanish.
smaller = 2*p-3
possible = [a for a in range(1, smaller+1) if a >= p-1 and a+p-2 <= smaller]
assert possible == [p-1]
moment = (-2*possible[0]) % p
assert moment != 0
print("M", smaller, "possible positive support", possible, "first moment", moment, "required 0")

# Take every p-subset of [0,20] once. Normalize by translation only.
M = 2*p-2
counts = Counter()
mass = shapes = 0
for tail in combinations(range(1, M+1), p-1):
    weight = M+1-tail[-1]
    mask = 1+sum(1 << x for x in tail)
    mass += weight
    shapes += 1
    for x in (0,)+tail:
        face = mask ^ (1 << x)
        counts[face//(face & -face)] += weight

assert shapes == comb(M, p-1)
assert mass == comb(M+1, p) and mass % p == 1
assert len(counts) == comb(M, p-2)
assert sum(counts.values()) == p*mass
for face, count in counts.items():
    assert face & 1 and face.bit_count() == p-1
    assert count == p*(M+2-face.bit_length()) and count % p == 0
print("M", M, "shapes", shapes, "mass", mass, "mod p", mass % p)
print("normalized faces", len(counts), "incidences", sum(counts.values()), "all zero mod p")
