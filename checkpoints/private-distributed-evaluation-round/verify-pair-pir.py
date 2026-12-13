#!/usr/bin/env python3
"""Verify the Boolean shift identities and run a two-server PIR example.
No dependencies beyond Python 3.10+. All addition in the identities is XOR.
"""
from collections import Counter
from itertools import combinations, product
from math import comb
from random import Random

# Numbering in the note is 1 through 6. Rotation fixes 6.
BASE = """12 13 46 56
12 23 46 56
12 34 16 56
12 34 36 56
12 24 36 56
12 35 26 46
12 34 46 56
12 35 36 46
13 24 16 56""".splitlines()
P5 = ["14 24 35", "14 25 34", "15 24 34"]
P4 = ["12 34"]


def polynomial(arity):
    def rotate(v, step):
        return (v-1+step) % 5 if v < 6 else 5
    rows = {4:P4, 5:P5, 6:BASE}[arity]
    out = []
    for row in rows:
        for s in range(5 if arity == 6 else 1):
            edges = tuple(sorted(tuple(sorted(rotate(int(i), s) for i in e))
                                 for e in row.split()))
            assert len(set(edges)) == len(edges)
            out.append(edges)
    assert len(set(out)) == len(out)
    return out


def expansion(poly):
    """(J,S) is the monomial product_{e in J} Y_e * product_{i in S} X_i."""
    out = set()
    for term in poly:
        for flags in product((0, 1), repeat=len(term)):
            J = tuple(e for e, use_y in zip(term,flags) if use_y)
            S = tuple(sorted({i for e,use_y in zip(term,flags) if not use_y for i in e}))
            out.symmetric_difference_update({(J,S)})
    return out


def certificate():
    residual = {}
    for t in (4, 5, 6):
        poly = polynomial(t)
        out = expansion(poly)
        top = ((), tuple(range(t)))
        assert {m for m in out if len(m[1])>3} == {top}
        out.remove(top)
        residual[t] = sorted(out)
        print(f"P{t}: {len(poly)} terms. Residual counts by input degree",
              dict(sorted(Counter(len(s) for j,s in out).items())))
    return residual


def exhaustive_masks():
    # Bit position y simultaneously represents one of the 32768 possible masks.
    edges = list(combinations(range(6),2))
    masks = 1 << len(edges)
    ones = (1 << masks) - 1
    y = {e: (ones // ((1 << (2 << j))-1)) * (((1 << (1 << j))-1) << (1 << j))
         for j,e in enumerate(edges)}
    poly = polynomial(6)
    values = []
    for x in range(64):
        v = {e:word ^ (ones if all((x >> i)&1 for i in e) else 0)
             for e,word in y.items()}
        r = ones if x == 63 else 0
        for term in poly:
            tmp = ones
            for e in term:
                tmp &= v[e]
            r ^= tmp
        values.append(r)
    for i in range(6):
        for j in range(64):
            if j & (1 << i):
                values[j] ^= values[j ^ (1 << i)]
    assert all(w == 0 for s,w in enumerate(values) if s.bit_count()>3)
    print("P6: exhaustive check passed on",64*masks,"(input, mask) pairs")


def basis(indices, q):
    for size in indices:
        for blocks in combinations(range(6),size):
            for labels in product(range(1,q), repeat=size):
                yield tuple(zip(blocks,labels))


def indicator(x, mon):
    return int(all(x[i] == a for i,a in mon))


def coefficients(truth, q):
    # The reference symbol is zero. Mixed differences give the product-basis coefficients.
    table = dict(truth)
    for i in range(6):
        for key in table:
            if key[i]:
                table[key] ^= table[key[:i]+(0,)+key[i+1:]]
    return [tuple((i,a) for i,a in enumerate(key) if a) for key,c in table.items() if c]


def query(x,q,rng):
    y = {e:rng.randrange(2) for e in basis([2],q)}
    v = {e:r^indicator(x,e) for e,r in y.items()}
    return v,y


def server_a(v, coeffs):
    answer = 0
    polys = {t:polynomial(t) for t in (4,5,6)}
    for mon in coeffs:
        if len(mon) < 4:
            continue
        for term in polys[len(mon)]:
            answer ^= int(all(v[mon[i],mon[j]] for i,j in term))
    return answer


def server_b(y, coeffs, q, residual):
    reply = dict.fromkeys(basis(range(4),q),0)
    for mon in coeffs:
        if len(mon) < 4:
            reply[mon] ^= 1
            continue
        for J,S in residual[len(mon)]:
            if all(y[mon[i],mon[j]] for i,j in J):
                reply[tuple(mon[i] for i in S)] ^= 1
    return reply


def decode(x, bit, reply):
    for mon,c in reply.items():
        bit ^= c & indicator(x,mon)
    return bit


def end_to_end(residual):
    rng = Random(261215483)
    for q, trials in [(2,64),(3,5),(4,4)]:
        inputs = list(product(range(q), repeat=6))
        truth = {x:rng.randrange(2) for x in inputs}
        coeffs = coefficients(truth,q)
        for x in (inputs if q==2 else rng.sample(inputs,trials)):
            v,y = query(x,q,rng)
            a = server_a(v,coeffs)
            b = server_b(y,coeffs,q,residual)
            assert decode(x,a,b)==truth[x]
            assert len(y)==len(v)==15*(q-1)**2
            assert len(b)==sum(comb(6,i)*(q-1)**i for i in range(4))
        print(f"q={q}: {trials} retrievals, bits ({len(v)},{len(y)},1,{len(b)})")



def check_five_variable_lower_bound():
    """Rule out an arbitrary P with degree <= 2 residual on five inputs.

    Variables are the five singleton and ten pair features. We average over
    C5, whose order is odd. Each pivot row below is a GF(2) bit vector.
    """
    n = 5
    full = (1 << n) - 1
    features = [1 << i for i in range(n)]
    features += [(1 << i) | (1 << j) for i,j in combinations(range(n),2)]
    count = 1 << len(features)
    union = [0] * count
    rotate = [0] * count
    rep = [0] * count
    perm = [features.index(((t << 1) & full) | (t >> (n-1))) for t in features]
    for mask in range(1,count):
        low = mask & -mask
        rest = mask ^ low
        i = low.bit_length() - 1
        union[mask] = union[rest] | features[i]
        rotate[mask] = rotate[rest] | (1 << perm[i])

    columns = {}
    for mask in range(1,count):
        if rep[mask]:
            continue
        t = mask
        for _ in range(n):
            rep[t] = mask
            t = rotate[t]
        assert t == mask
        if union[mask] == full:
            columns[mask] = len(columns)

    residual_sets = [[] for _ in range(full+1)]
    for mask in range(1,count):
        if union[mask].bit_count() >= 3:
            residual_sets[union[mask]].append(mask)

    pivots = {}
    def reduce_mod_rows(row):
        while row:
            i = row.bit_length()-1
            if i not in pivots:
                return row
            row ^= pivots[i]
        return 0

    # Coefficient of Y_J X_S. Every contributing monomial has endpoint
    # union union[J] | S. For full union, no missing column can intervene.
    for j in sorted(range(1,count),key=lambda t: (-t.bit_count(),t)):
        if j != rep[j] or j.bit_count()+2 > len(features):
            continue
        for s, remainders in enumerate(residual_sets):
            if (union[j] | s) != full or not remainders:
                continue
            row = 0
            for k in remainders:
                if not (j & k):
                    row ^= 1 << columns[rep[j|k]]
            row = reduce_mod_rows(row)
            if row:
                pivots[row.bit_length()-1] = row

    # Each orbit has size 1 or 5, so every unknown occurs once modulo two
    # in the coefficient of X_1...X_5 with no mask variable.
    target = (1 << len(columns))-1
    assert (len(columns),len(pivots)) == (5649,5628)
    assert reduce_mod_rows(target) == 0
    print("Five inputs: 5649 orbits, rank 5628. Full-product row reduces to 0.")


if __name__ == "__main__":
    resid = certificate()
    exhaustive_masks()
    end_to_end(resid)
    check_five_variable_lower_bound()
