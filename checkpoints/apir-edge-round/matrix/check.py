"""Replay the port criterion on a whole honest integer-histogram query graph."""
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import product


def histogram(seed):
    bits = [(seed >> i) & 1 for i in range(4)]
    return tuple(sum(bits[i] for i in range(4) if ((i >> j) & 1) == k)
                 for j in range(2) for k in range(2))


def integrate(edges):
    """Assign bit-vectors. On failure return an odd-colour cycle discrepancy."""
    incident = defaultdict(list)
    for a, b, i in edges:
        incident[a].append((b, i))
        incident[b].append((a, i))
    rows = {}
    for root in incident:
        if root in rows:
            continue
        rows[root] = 0
        queue = deque([root])
        while queue:
            a = queue.popleft()
            for b, i in incident[a]:
                demand = rows[a] ^ (1 << i)
                if b not in rows:
                    rows[b] = demand
                    queue.append(b)
                elif rows[b] != demand:
                    return None, rows[b] ^ demand
    return rows, 0


def run():
    n = 4
    seeds = range(1 << n)
    hist = [histogram(b) for b in seeds]
    fibers = defaultdict(list)
    for b in seeds:
        fibers[hist[b]].append(b)
    slot = [fibers[hist[b]].index(b) for b in seeds]
    merged, split = [], []
    for i in range(n):
        before, after = Counter(), Counter()
        for b in seeds:
            c = b ^ (1 << i)
            left, right = (0, hist[b]), (1, hist[c])
            merged.append((left, right, i))
            split.append((left + (slot[b],), right + (slot[c],), i))
            before[hist[b]] += 1
            after[hist[c]] += 1
        assert before == after == Counter(hist)
    rows, syndrome = integrate(merged)
    assert rows is None and syndrome != 0
    route = [6]
    for i in range(n):
        route.append(route[-1] ^ (1 << i))
    assert route[-1] == 9 and hist[route[0]] == hist[route[-1]]
    assert len({(t % 2, hist[b]) for t, b in enumerate(route[:-1])}) == n
    rows, syndrome = integrate(split)
    assert rows is not None and syndrome == 0
    # Integrate independently on the double cover; labels need not equal seeds.
    tested = 0
    for a, b, i in split:
        p, q = rows[a], rows[b]
        assert p ^ q == (1 << i)
        sign = ((q >> i) & 1) - ((p >> i) & 1)
        for ell in (2, 3, 5):
            for x in product(range(ell), repeat=n):
                signed_sum = sum((((q >> j) & 1) - ((p >> j) & 1)) * value
                                 for j, value in enumerate(x))
                assert (sign * signed_sum - x[i]) % ell == 0
                tested += 1
    m = Counter()
    for node, row in rows.items():
        m[row] += Fraction(len(fibers[node[1]]), len(seeds))
    z = sum(m.values())
    overlaps = [sum(min(m[x], m[x ^ (1 << i)]) for x in range(1 << n))
                for i in range(n)]
    assert min(overlaps) >= 1
    assert integrate([("l", "r", 0), ("l", "r", 1)])[1] == 3
    print("two roles, N=4, two public singleton tables of two cells each")
    print(f"seed count {len(seeds)}, physical addresses per role {len(fibers)}")
    print("multiplicities:", dict(sorted(Counter(map(len, fibers.values())).items())))
    print("honest events per target",len(seeds),"all four marginal tables agree")
    print("unseparated-port offending cycle, vertex addresses with roles:")
    for t, b in enumerate(route):
        print(t % 2, hist[b], "seed", b)
    print("four edge colours: 0,1,2,3; integrated parity syndrome 15")
    print("two ports where needed: edges",len(split),"port vertices",len(rows))
    print("native-field signed-decoding equalities",tested,"on all x in F2,F3,F5")
    print("total rational variable-port capacity",z,"folded-direction overlaps",overlaps)
    print("two parallel edges with distinct colours: syndrome 3")


if __name__ == "__main__":
    run()
