"""Exact finite checks for adaptive majority lowering and its propagation limit."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import comb


def insert(poly, monomial, value):
    poly[monomial] += value
    if not poly[monomial]:
        del poly[monomial]


def majority(first, size, slot):
    if size == 0:
        return {}
    threshold = size // 2 + 1
    coefficients = {}
    for subset in range(1 << size):
        weight = subset.bit_count()
        if weight >= threshold:
            monomial = tuple((first + j, slot) for j in range(size) if subset >> j & 1)
            coefficients[monomial] = (-1) ** (weight - threshold) * comb(weight-1, threshold-1)
    return coefficients


@lru_cache(None)
def lower(first, slot, slots, budget):
    if slots == 0:
        return {(): 1}
    coefficients = defaultdict(int)
    for r in range(budget + 1):
        length = 2*r + 1
        tail = lower(first + length, slot + 1, slots - 1, budget - r)
        for width, sign in ((length, 1), (max(0, length-2), -1)):
            for head, c in majority(first, width, slot).items():
                for suffix, v in tail.items():
                    insert(coefficients, head + suffix, sign * c * v)
    return coefficients


def shifted(poly, bits):
    result = defaultdict(int)
    for monomial, c in poly.items():
        for choice in range(1 << len(monomial)):
            factors = []
            for index, pair in enumerate(monomial):
                if choice >> index & 1:
                    factors.append(pair)
                elif not bits[pair[1]]:
                    break
            else:
                insert(result, tuple(factors), c)
    return result


def test_polynomials():
    for slots, d in ((2,1), (3,2), (4,2), (2,3)):
        rows = slots + 2*d
        poly = lower(0,0,slots,d)
        assert all(len(set(i for i,j in monomial)) == len(monomial) for monomial in poly)
        assert max(i for monomial in poly for i,j in monomial) < rows
        for bits in product(range(2), repeat=slots):
            expansion = shifted(poly,bits)
            assert expansion.get((),0) == int(all(bits))
            assert all(not monomial or len(monomial) > d for monomial in expansion)
            for p in (3,5,7):
                # Positions are allocated by quotient and remainder in base p.
                for term in expansion:
                    exponent = sum(p ** (i//(p-1)) for i,j in term)
                    weight = 0
                    while exponent:
                        exponent,remainder = divmod(exponent,p)
                        weight += remainder
                    assert weight == len(term)
        print(f'Z: D={slots}, d={d}, t={rows}, {len(poly)} monomials, all {2**slots} centers and digit weights p=3,5,7')


def maj3(a,b,c):
    return a*b + b*c + a*c - 2*a*b*c


def test_true_gate():
    p = 3
    signs = list(product((1,-1),repeat=4))
    checked = 0
    for x,y in product(range(2),repeat=2):
        left_names = {v: Counter() for v in signs}
        for raw in product(range(p), repeat=8):
            constant = 0
            singletons = [0]*4
            for v in signs:
                left = tuple((raw[j]+v[j//2]*(y if j%2 else x))%p for j in range(8))
                left_names[v][left] += 1
                a,b,c,d,e,f,g,h = [v[j//2]*left[j] for j in range(8)]
                value = a*maj3(d,f,h) + (maj3(a,c,e)-a)*h
                constant += value
                for j in range(4):
                    singletons[j] += v[j]*value
                checked += 1
            assert (constant-16*x*y)%p == 0
            assert all(s%p==0 for s in singletons)
        assert all(len(names)==p**8 and set(names.values())=={1} for names in left_names.values())
    print(f'F3: {checked} true shifted matrices, complete marginals uniform, top retained and four near-top drops')


def parity(bits):
    return -1 if bits.bit_count()%2 else 1


def test_restriction():
    n,k = 8,2
    terminal = [0, 1, 255]
    missing = next(r for r in range(1<<k) if r not in [t%(1<<k) for t in terminal])
    target = missing | (((1<<n)-1) ^ ((1<<k)-1))
    trace = 0
    observed_targets = set()
    row_values = [[] for _ in range(1<<k)]
    for b in range(0, 1<<n, 1<<k):
        right = None
        for u in range(1<<k):
            observed_targets.add(u^b)
            labels = [(b>>j)&1 for j in range(n)]
            answer = 0
            for level in range(2):
                pads = []
                rows = []
                for row in range(n):
                    v = parity((1<<row)&u)
                    entries = []
                    for label in labels:
                        pad = 4 if row<k else 4-label
                        word = pad + v*label
                        assert 0<pad<15 and 0<word<16
                        if row>=k:
                            assert word==4
                        pads.append(pad)
                        entries.append(v*word)
                    rows.append(entries)
                a,c,e,g = [row[0]+row[-1] for row in rows[:4]]
                d,f,h = [row[2]+row[-2] for row in rows[1:4]]
                answer += a*maj3(d,f,h)+(maj3(a,c,e)-a)*h
                labels = [x>>j&1 for x in pads for j in range(4)]
            row_values[u].append(answer)
            if right is None:
                right = labels
            assert right == labels
            trace += parity(missing&u)*parity((u^b)&target)*parity(b&target)
        assert all(sum(parity((t^missing)&u) for u in range(1<<k))==0 for t in terminal)
    assert trace == 1<<n and len(observed_targets) == 1<<n
    for values in row_values:
        for j in range(n-k):
            for index in range(len(values)):
                if index >> j & 1:
                    values[index] -= values[index ^ (1<<j)]
        assert all(v==0 or j.bit_count()<=k for j,v in enumerate(values))
    cost = (1<<k)*sum(comb(n-k,j) for j in range(k+1)) + 2*(1<<(n-k))
    assert cost==216 and cost < 1<<n
    print(f'Counting: d_L=1, d_R=2, R≤{k}, dimension budget={cost} < N={1<<n}')
    print(f'2-layer collision: n={n}, k={k}, T={target}, {1<<n} genuine seeds, terminal projection 0, required joint Walsh sum {trace}')


if __name__ == "__main__":
    test_polynomials()
    test_true_gate()
    test_restriction()
