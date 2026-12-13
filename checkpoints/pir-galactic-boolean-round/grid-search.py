"""Generate orbit representatives for the two 9-position certificates."""
from functools import lru_cache
from itertools import combinations
from grid import bits, orbit, read_seeds


def find(m, n, cutoff):
    # r=t=1. Canonical rows represent F2 sums over odd-order orbits.
    full_x, full_z = (1 << m)-1, (1 << n)-1
    index = {(0, full_x, full_z): 0}

    @lru_cache(None)
    def image(h):
        return tuple(d[0] for d in orbit(m, n, (h, 0, 0)))

    sx = [tuple(d[1] for d in orbit(m, n, (0, u, 0))) for u in range(1 << m)]
    sz = [tuple(d[2] for d in orbit(m, n, (0, 0, u))) for u in range(1 << n)]

    @lru_cache(None)
    def best(h):
        values = image(h)
        a = min(values)
        return a, [i for i, x in enumerate(values) if x == a]

    def canonical(h, x, z):
        a, ii = best(h)
        return min((a, sx[x][i], sz[z][i]) for i in ii)

    @lru_cache(None)
    def support(h):
        x = z = 0
        for e in bits(h):
            x |= 1 << (e//n)
            z |= 1 << (e % n)
        return x, z

    def candidates():
        for degree in range(max(m-1, n-1), cutoff+1):
            for edges in combinations(range(m*n), degree):
                h = sum(1 << i for i in edges)
                if best(h)[0] != h:
                    continue
                u, v = support(h)
                if u.bit_count()+1 < m or v.bit_count()+1 < n:
                    continue
                for x in [1 << i for i in reversed(range(m))]+[0]:
                    if x | u != full_x:
                        continue
                    for z in [1 << j for j in reversed(range(n))]+[0]:
                        if z | v == full_z and canonical(h, x, z) == (h, x, z):
                            yield h, x, z

    def column(h, x, z):
        vector = 0
        d = h
        while d:
            u, v = support(d)
            if (not x & u and (x | u).bit_count() >= 2 and
                    (z | v).bit_count() >= 2 and (x or u.bit_count() % 2 == 0)):
                idx = canonical(h ^ d, x | u, z | v)
                vector ^= 1 << index.setdefault(idx, len(index))
            d = (d-1) & h
        return vector

    basis, names = {}, []
    for name in candidates():
        b = column(*name)
        if not b:
            continue
        witness = 1 << len(names)
        names.append(name)
        while b:
            i = b.bit_length()
            if i not in basis:
                basis[i] = b, witness
                break
            v, u = basis[i]
            b ^= v
            witness ^= u
        if 1 in basis:
            break
    print(f'{m}x{n} cutoff={cutoff} scanned={len(names)}',
          f'rows_seen={len(index)} rank_seen={len(basis)} solved={1 in basis}')
    if 1 in basis:
        return [names[i] for i in bits(basis[1][1])]
    return None


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    for m, n in [(3, 6), (4, 5)]:
        assert find(m, n, n-1) is None
        solution = find(m, n, n)
        assert solution == read_seeds(m, n)
        print(f'{len(solution)} orbit seeds agree with grid-{m}{n}.txt')
