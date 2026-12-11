"""Replay the two coprime block-distance gates with exact local addresses."""
from itertools import combinations, product
from math import comb, factorial, prod
from random import Random


def names(m, q, degree):
    return [(positions, labels)
            for h in range(min(m, degree) + 1)
            for positions in combinations(range(m), h)
            for labels in product(range(1, q), repeat=h)]


def active(x, term):
    positions, labels = term
    return all(x[p] == a for p, a in zip(positions, labels))


def column_coefficients(m, z, terms, fun):
    answer = []
    for pos, val in terms:
        total = 0
        for mask in range(1 << len(pos)):
            x = [0] * m
            for i, k in enumerate(pos):
                if mask >> i & 1:
                    x[k] = val[i]
            dist = sum(a != b for a, b in zip(x, z))
            total += (-1) ** (len(pos) - mask.bit_count()) * fun(dist)
        answer.append(total)
    return answer


def digits(a, base, length):
    result = []
    for _ in range(length):
        a, r = divmod(a, base)
        result.append(r)
    return tuple(result)


def encode(state, ell):
    rank = 0
    for t in reversed(state):
        rank = ell * rank + t
    return rank


def mate(slot, step, ell):
    modulus = ell ** len(step)
    capacity = 1 << (modulus - 1).bit_length()
    start = digits(slot % modulus, ell, len(step))
    if ell == 2:
        return encode(tuple((x + y) % ell for x, y in zip(start, step)), ell)
    coset = sorted(encode(tuple((x + c*y) % ell for x, y in zip(start, step)), ell)
                   for c in range(ell))
    assert len(set(coset)) == ell
    line = [r for q in coset for r in (q, q + modulus) if r < capacity]
    dest = line[(line.index(slot) + len(line)//2) % len(line)]
    assert dest % modulus != slot % modulus
    return dest


def valuation(n, p):
    s = 0
    while n % p == 0:
        n //= p
        s += 1
    return s


def branch(m, q, ell, period, exhaust):
    entries = list(product(range(q), repeat=m))
    terms = names(m, q, period - 1)
    k = m // period
    out_terms = names(m, q, k)
    scale = period**k * ell**valuation(factorial(k), ell)
    def filter_value(j):
        num = scale * prod(period*h - j for h in range(1, k+1))
        denom = period**k * factorial(k)
        value, r = divmod(num, denom)
        assert not r
        return value
    gates = [tuple(c % ell for c in column_coefficients(m, z, terms, lambda t: int(t%period==0))) for z in entries]
    selectors = [column_coefficients(m, z, out_terms, filter_value) for z in entries]
    features = [tuple(int(active(x, t)) for t in terms) for x in entries]
    addresses = [tuple(int(active(x, t)) for t in out_terms) for x in entries]
    M = ell**len(terms)
    cap = 1 << (M-1).bit_length()
    rng = Random(715)
    slots = range(cap) if exhaust else sorted({0, cap-1, M-1, (M+3) % cap, *(rng.randrange(cap) for _ in range(11))})
    keys = {}
    def keys_at(slot):
        node = slot % M
        if node not in keys:
            rr = digits(node, ell, len(terms))
            keys[node] = [sum(a*b for a,b in zip(rr, coeff)) % ell for coeff in gates]
        return keys[node]
    for x, step, decoder in zip(entries, features, addresses):
        image = set()
        ker = [sum(a*b for a,b in zip(decoder, coef)) for coef in selectors]
        for z, coeff, b in zip(entries, gates, ker):
            j = sum(a!=d for a,d in zip(x,z))
            assert sum(a*b for a,b in zip(step,coeff))%ell == int(j%period == 0)
            assert b == filter_value(j)
        for slot in slots:
            end = mate(slot, step, ell)
            image.add(end)
            right, left = keys_at(slot), keys_at(end)
            at = entries.index(x)
            sep = left[at] if left[at] else right[at]
            sign = int(left[at]==sep)-int(right[at]==sep)
            assert abs(sign) == 1 and sep>0
            for i, b in enumerate(ker):
                assert sign * b * (int(left[i]==sep)-int(right[i]==sep)) == scale*(i==at)
        if exhaust:
            assert len(image) == cap
    return scale, len(slots)*len(entries)**2, (M-1).bit_length(), (ell-1)*len(out_terms)



def rank_mod(rows, p):
    basis = {}
    for row in rows:
        v = [x % p for x in row]
        for i in sorted(basis):
            if v[i]:
                a = v[i]
                v = [(x-a*y) % p for x,y in zip(v,basis[i])]
        j = next((i for i,vv in enumerate(v) if vv), None)
        if j is not None:
            inv = pow(v[j], -1, p)
            basis[j] = [(inv*x) % p for x in v]
    return len(basis)


def joint_witness():
    m,q,ell,period = 4,3,3,3
    labels = list(product(range(q),repeat=m))
    ts, rs = names(m,q,2), names(m,q,1)
    gs = [column_coefficients(m,z,ts,lambda j:int(j%period==0)) for z in labels]
    c = [column_coefficients(m,z,rs,lambda j:3-j) for z in labels]
    def matrix(slot):
        pad = digits(slot % (3**len(ts)),3,len(ts))
        keys = [sum(a*b for a,b in zip(pad,col))%3 for col in gs]
        return [[coef[h]*int(key==k) for key,coef in zip(keys,c)]
                for h in range(len(rs)) for k in (1,2)]
    x=(0,1,0,2)
    target=[int(y==x) for y in labels]
    step=[int(active(x,t)) for t in ts]
    rng = Random(42)
    slot = rng.randrange(3**len(ts))
    end = mate(slot,step,ell)
    right,left = matrix(slot),matrix(end)
    for title,bank in [('right',right),('left',left),('joint',right+left)]:
        old,new=rank_mod(bank,5),rank_mod(bank+[target],5)
        assert new==old+int(title!='joint')
        print(f'  F5 {title} rank before/after adjoining target: {old}/{new}')
    print(f'  honest 81-record edge x={x}, right slot {slot}, left slot {end}')

if __name__=='__main__':
    for m,q,periods,ex in [(3,2,(2,3),True), (7,2,(4,3),False), (4,3,(2,3),False)]:
        s2, c2, u2, w2 = branch(m,q,2,periods[0],ex)
        s3, c3, u3, w3 = branch(m,q,3,periods[1],ex)
        b = pow(s3,-1,s2) if s2>1 else 0
        a = (1-b*s3)//s2
        assert a*s2+b*s3==1
        print(f'm={m}, alphabet={q}, periods={periods}, fair slot selection={"all" if ex else "fixed plus deterministic sample"}')
        print(f'  branch coefficient checks {c2}, {c3}; both include every target at the fixed right zero slot')
        print(f'  scales {s2}, {s3}; Bezout {a}, {b}; lengths {u2+u3},{u2+u3},{w2+w3},{w2+w3}')

    joint_witness()
