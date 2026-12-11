"""Exact checks for the local table graph and the two-bit decoder dichotomy."""
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations, product

def table_graph(n, d):
    labels = range(2**n)
    tables = tuple(combinations(range(n), d))
    def cell(x, t):
        return sum(((x >> bit) & 1) << j for j, bit in enumerate(t))
    directions = [tuple(int(cell(x, t) == b) for t in tables for b in range(2**d))
                  for x in labels]
    width = len(directions[0])
    seeds = {}
    for b in range(2**len(labels)):
        seeds[b] = tuple(sum(directions[i][j] for i in labels if b >> i & 1)
                         for j in range(width))
    graph = defaultdict(set)
    for b, q in seeds.items():
        for i in labels:
            if b >> i & 1:
                continue
            t = seeds[b ^ (1 << i)]
            graph[q].add((t, 1, i))
            graph[t].add((q, -1, i))
    return directions, graph

def local_lifts(n, d):
    delta, graph = table_graph(n, d)
    g = 2**(d + 1)
    radius = (g - 2) // 2
    num_edges = sum(map(len, graph.values())) // 2
    verified = set()
    max_size = 0
    for root in graph:
        queue = deque([(root, 0)])
        potential = {root: (0,) * (2**n)}
        while queue:
            v, depth = queue.popleft()
            if depth == radius:
                continue
            for w, sign, i in graph[v]:
                if w not in potential:
                    p = list(potential[v]); p[i] += sign
                    potential[w] = tuple(p)
                    queue.append((w, depth + 1))
        max_size = max(max_size, len(potential))
        for v, p in potential.items():
            for w, sign, i in graph[v]:
                if w in potential:
                    diff = tuple(b - a for a, b in zip(p, potential[w]))
                    assert diff == tuple(sign * int(j == i) for j in range(2**n))
                    verified.add((v, w, i))
    assert len(verified) == num_edges * 2
    print(f'free bits={n}, table size={d}: {len(graph)} honest tables, {num_edges} edges, '
          f'radius={radius}, maximum ball={max_size}, all {len(verified)} orientations covered')
    # The checkerboard supported on the first (d+1) bits is a genuine signed trade.
    m = 2**(d+1)
    for j in range(len(delta[0])):
        assert sum((-1)**i.bit_count() * delta[i][j] for i in range(m)) == 0

def decoder_test(n=3):
    xs = range(2**n)
    full = 2**len(xs)-1
    demand = [sum(((x>>i)&1)<<x for x in xs) for i in range(n)]
    count = Counter()
    for a,b in product(range(full+1), repeat=2):
        class_mask = [0]*4
        for x in xs:
            class_mask[2*((a>>x)&1) + ((b>>x)&1)] |= 1<<x
        for table in range(16):
            truth = sum(v for i,v in enumerate(class_mask) if table>>i&1)
            if truth not in demand:
                continue
            if table.bit_count() == 2:
                assert truth in [a, b, a^b, full^a, full^b, full^a^b]
                count['balanced'] += 1
            else:
                changes = [mask for mask in [a,b,full^a,full^b]
                           if mask.bit_count()*4 >= len(xs)
                           and (not (mask & truth) or not (mask & (full ^ truth)))]
                assert changes
                count['unbalanced'] += 1
    print(f'All decoder tables with two arbitrary three-bit database functions: {dict(count)}')

if __name__ == '__main__':
    local_lifts(3,1)
    local_lifts(3,2)
    decoder_test()
