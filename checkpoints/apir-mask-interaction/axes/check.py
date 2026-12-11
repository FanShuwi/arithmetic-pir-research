"""Pointwise integral reconstruction from the actually packed, site-local rows."""
from itertools import product, combinations
from math import comb


def subsets(indices, limit):
    return (s for h in range(limit + 1) for s in combinations(indices, h))


def projected(q, z):
    return tuple(row[symbol] for row, symbol in zip(q, z))


def other(q, i):
    return tuple(tuple(bit ^ (symbol != target) for symbol, bit in enumerate(row))
                 for row, target in zip(q, i))


def trunc(b, k):
    return sum((-1) ** j * comb(b, j) for j in range(min(b, k) + 1))


def coefficient(z, i, pattern, target_pattern, k_right, right):
    differing = [t for t in range(len(i)) if pattern[t] != target_pattern[t]]
    if right:
        return 0 if differing else trunc(sum(x != y for x, y in zip(z, i)), k_right)
    b = len(differing)
    if b <= k_right:
        return 0
    return -trunc(b, k_right) * all(z[t] == i[t] for t in range(len(i)) if t not in differing)


def run_packet(q, i, k, k_right, right):
    axes = tuple(range(len(i)))
    m = len(q[0])
    words = list(product(range(m), repeat=len(i)))
    cells = {}
    for z in words:
        cells.setdefault(projected(q, z), []).append(z)
    reconstructed = dict.fromkeys(words, 0)
    slots = []
    client = []
    for pattern, records in sorted(cells.items()):
        classes = [tuple(s for s in range(m) if q[t][s] == pattern[t]) for t in axes]
        baseline = [c[0] for c in classes]
        for support in subsets(axes, k):
            for keys in product(*(classes[t][1:] for t in support)):
                # Server only needs q and the database for this measurement.
                matching = [z for z in records if all(z[t] == v for t, v in zip(support, keys))]
                slots.append(sum(database(z, m) for z in matching))
                # Client computes the integer coefficient by anchored differences.
                coef = 0
                for active in subsets(tuple(range(len(support))), len(support)):
                    z0 = baseline.copy()
                    for j in active:
                        z0[support[j]] = keys[j]
                    coef += ((-1) ** (len(support) - len(active)) *
                             coefficient(z0, i, pattern, projected(q, i), k_right, right))
                client.append(coef)
                for z in matching:
                    reconstructed[z] += coef
    for z in words:
        assert reconstructed[z] == coefficient(z, i, projected(q,z), projected(q,i), k_right, right)
    width = sum(comb(len(i), j) * (m-2)**j * 2**(len(i)-j) for j in range(k+1))
    assert len(slots) <= width
    return reconstructed, sum(a*b for a,b in zip(slots,client)), len(slots), width


def database(z, m):
    return (sum((a+1)*m**j for j,a in enumerate(z)) % 13)-6


def test(d, m, k_right, k_left, right, i):
    left = other(right, i)
    r, vr, nr, wr = run_packet(right, i, k_right, k_right, True)
    l, vl, nl, wl = run_packet(left, i, k_left, k_right, False)
    assert all(r[z]+l[z] == int(z == i) for z in r)
    assert vr+vl == database(i, m)
    print(f"d={d}, m={m}, orders R/L={k_right}/{k_left}, actual (padded) slots R/L={nr}({wr})/{nl}({wl}), {len(r)} integer columns correct")
    return r,l


def one_sided_restriction():
    # d=4, k_L=1. A is axes 0,1. The right mask is common for all free targets.
    m = 3
    right = ((0,1,1),(1,0,1),(0,1,0),(1,0,0))
    targets = list(product(range(m),repeat=2))
    for tail_i in targets:
        i = (0,0)+tail_i
        left=other(right,i)
        for tail_y in targets:
            banks = {}
            target_on_unit = 0
            for bits in product((0,1),repeat=2):
                z=bits+tail_y
                if z == i:
                    target_on_unit += (-1)**sum(bits)
                for key in subsets(tuple(range(4)),1):
                    slot=(projected(left,z),key,tuple(z[t] for t in key))
                    banks[slot]=banks.get(slot,0)+(-1)**sum(bits)
            assert not any(banks.values())
            assert target_on_unit == int(i[2:]==tail_y)
    print("One common right mask: all 9 free targets against 9 independent database units have identically zero left order-one banks; target evaluation matrix is I_9")


i = (0,)*5
r,l=test(5,3,2,2,((0,0,1),)*5,i)
z=(1,1,1,0,0)
assert (r[z],l[z])==(1,-1)
print("Five-axis wrong column 11100: actual R/L contractions +1/-1")
test(4,3,1,2,((1,1,1),(0,0,0),(1,0,0),(0,1,1)),(1,0,2,1))
test(3,3,0,2,((0,0,1),(0,1,0),(1,0,0)),(1,2,0))
one_sided_restriction()
