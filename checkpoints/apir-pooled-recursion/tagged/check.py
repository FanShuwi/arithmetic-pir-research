"""Exact replay of tagged active/idle aggregation for the three-axis packet."""
from itertools import product

PIVOT = (2, 1, 0, 1, 2, 0, 0, 0)
CUTS = [(int(r, 16), int(l, 16)) for r, l in [
    ("6506", "1079"), ("9059", "4d06"), ("1071", "6586"), ("4d86", "9051"),
    ("1279", "6504"), ("4d04", "9259"), ("6584", "1271"), ("9251", "4d84")]]

def basis(vectors):
    pivots = {}
    for v in vectors:
        while v:
            k = v.bit_length() - 1
            if k not in pivots:
                pivots[k] = v
                break
            v ^= pivots[k]
    return list(pivots.values())

def span(generators):
    elements = [0]
    for g in generators:
        elements.extend(v ^ g for v in elements.copy())
    return elements

def flip(m, x):
    matched = sum(1 << (j*m+i) for j,i in enumerate(x))
    return 1 | ((((1 << (3*m))-1) ^ matched) << 1)

def local_bit(q, j, i, m):
    return (q >> (1+j*m+i)) & 1

def packed(q, m, words):
    patterns = {}
    ordered = []
    for j in range(3):
        for i in range(m):
            for a, pivot in enumerate(PIVOT):
                if j == pivot and ((a >> j) & 1) == local_bit(q, j, i, m):
                    patterns[a,i] = len(ordered)
                    ordered.append((a,i))
    assert len(ordered) == 4*m
    bank = (q & 1) * len(ordered)
    labels = []
    for z in words:
        pat = sum(local_bit(q, j, i, m) << j for j,i in enumerate(z))
        labels.append(bank + patterns[pat,z[PIVOT[pat]]])
    return ordered, labels

def decoder(q, p, x, m, order):
    # Tagged role 0 serves the old right query, role 1 the old left query.
    right, left = (q,p) if not(q & 1) else (p,q)
    b = sum(local_bit(right, j, i, m) << j for j,i in enumerate(x))
    orientation = -1 if q & 1 else 1
    result = []
    for role, query in enumerate([right,left]):
        cut = CUTS[b][role]
        for a,i in order[query]:
            t = int(i == x[PIVOT[a]])
            result.append(orientation * ((cut >> (2*a+t)) & 1))
    return result

def all_edges(m, blocks):
    words = list(product(range(m), repeat=3))
    shifts = [flip(m,x) for x in words]
    states = span(basis(shifts))
    orders, bins = {}, {}
    for q in states:
        orders[q], bins[q] = packed(q, m, words)
    row_checks = target_edges = 0
    full_states = list(product(states, repeat=blocks))
    for active in range(blocks):
        for x,s in zip(words,shifts):
            observed = set()
            for q in full_states:
                left = list(q)
                left[active] ^= s
                observed.add(tuple(left))
                decode = decoder(q[active],left[active],x,m,orders)
                for child in range(blocks):
                    # Entries from every child use these SAME row indices.
                    for z,r,l in zip(words,bins[q[child]],bins[left[child]]):
                        assert decode[r]-decode[l] == int((child,z)==(active,x))
                        row_checks += 1
                target_edges += 1
            assert len(observed) == len(full_states)
    print(f"m={m}, M={blocks}: {len(full_states)} whole-query seeds, {target_edges} true edges, {row_checks} integral column equalities, every left marginal is uniform")

def ranks():
    for m in (2,3,4,7):
        for blocks in (1,3,9):
            shifts = [flip(m,x) << (j*(3*m+1)) for j in range(blocks)
                      for x in product(range(m), repeat=3)]
            rank = len(basis(shifts))
            diff = len(basis(s ^ shifts[0] for s in shifts))
            assert rank == blocks*(3*m-2) and diff == rank-1
        print(f"m={m}, M=1,3,9: translation ranks M(3m-2), difference ranks one less")

if __name__ == "__main__":
    ranks()
    all_edges(2,2)
    all_edges(2,3)
