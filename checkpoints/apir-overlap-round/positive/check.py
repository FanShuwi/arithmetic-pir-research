"""Closure of actual endpoint identifications under all target-colored bijections."""
from collections import Counter

N_BITS = 3
N = 1 << N_BITS
MASKS = range(1 << N)

def direction(z, supports):
    return tuple(int((z & u) == c) for u in supports
                 for c in range(N) if c & ~u == 0)

def integer_queries(supports):
    columns = [direction(z, supports) for z in range(N)]
    queries = [tuple(0 for x in columns[0])]
    for z in range(N):
        queries.extend(tuple(a+b for a,b in zip(v, columns[z])) for v in list(queries))
    return queries

class DSU:
    def __init__(self, size):
        self.labels = list(range(size))
    def find(self, i):
        while self.labels[i] != i:
            i, self.labels[i] = self.labels[i], self.labels[self.labels[i]]
        return i
    def join(self, i, j):
        i, j = self.find(i), self.find(j)
        if i == j:
            return False
        self.labels[i] = j
        return True

def check(supports):
    # Use both endpoint roles explicitly, including every actual directed seed/target event.
    queries = integer_queries(supports)
    width = len(MASKS)
    parts = DSU(2*width)
    for role in (0, 1):
        seen = {}
        for b, q in enumerate(queries):
            u = role*width + b
            if q in seen:
                parts.join(u, seen[q])
            else:
                seen[q] = u
    rounds = 0
    while True:
        changed = False
        for role in (0, 1):
            representatives = {}
            for b in MASKS:
                vertex = role*width + b
                c = parts.find(vertex)
                if c not in representatives:
                    representatives[c] = b
                else:
                    t = representatives[c]
                    for i in range(N):
                        changed |= parts.join((1-role)*width + (b ^ (1<<i)),
                                              (1-role)*width + (t ^ (1<<i)))
        if not changed:
            break
        rounds += 1
    ranks = [sum(all((m & ~u) != 0 for u in supports) for m in range(N)),
             sum(any((m & ~u) == 0 for u in supports) for m in range(N))]
    for role in (0, 1):
        map1, map2 = {}, {}
        for b, q in enumerate(queries):
            binary = tuple(x % 2 for x in q)
            t = parts.find(role*width + b)
            assert binary not in map1 or map1[binary] == t
            assert t not in map2 or map2[t] == binary
            map1[binary] = t
            map2[t] = binary
        assert len(map1) == 1 << ranks[1]
    pair = next((b, c, queries[b], queries[c]) for b in MASKS for c in range(b)
                if queries[b] != queries[c] and
                   all((x-y)%2 == 0 for x,y in zip(queries[b], queries[c])))
    print('tables',supports, 'actual integer addresses',len(set(queries)),
          'maximal reversible quotient addresses per role',len(map1),
          'rank',ranks[1], 'closure rounds',rounds,
          'honest oriented role-seed-edges',2*width*N)
    print('first distinct integer addresses forced equal at each role, seeds:',pair[:2],
          'addresses:', pair[2:])
    # Directly verify the integer cancellation between parity-opposite halves and
    # the binary support vector on the whole uncovered face.
    for s in range(N):
        if any(s & ~u == 0 for u in supports):
            continue
        half = [sum(1 << z for z in range(N) if not z & ~s and z.bit_count()%2 == p)
                for p in (0,1)]
        assert queries[half[0]] == queries[half[1]]
        assert half[0] ^ half[1] == sum(1 << z for z in range(N) if not z & ~s)
    for i in range(N):
        law = Counter(tuple(x%2 for x in queries[b ^ (1<<i)]) for b in MASKS)
        assert sorted(set(law.values())) == [1 << ranks[0]]
    print('binary quotient named marginal mass',next(iter(law.values())),
          '/',width,'for each class at every target')

if __name__ == '__main__':
    check((0b011,0b110))
    check((0b011,0b110,0b101))
