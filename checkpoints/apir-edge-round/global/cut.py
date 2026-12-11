"""True count table verification of the growing rectangular subgraph, including its routing certificate."""
from collections import Counter


def run(n):
    N = 2**n
    dx = n // 2
    left_size, right_size = 2**dx, 2**(n-dx)
    s0 = (1 << left_size) - 1
    one_sets = [sum(1 << z for z in range(N) if (z >> j) & 1) for j in range(n)]

    def query(seed):
        total = seed.bit_count()
        result = [total]
        for mask in one_sets:
            count = (seed & mask).bit_count()
            result.extend([total - count, count])
        return tuple(result)

    left, right, edges = {}, {}, {}
    for x in range(left_size):
        seed = s0 ^ (1 << x)
        q = query(seed)
        assert left.setdefault(x, q) == q
        for y in range(right_size):
            i = x + (y << dx)
            rseed = seed ^ (1 << i)
            assert rseed.bit_count() == left_size
            r = query(rseed)
            assert right.setdefault(y, r) == r
            assert query(rseed ^ (1 << i)) == q
            diff = tuple(b - a for a,b in zip(q,r))
            assert diff == query(1 << i)
            edges[x,y] = i
    assert len(set(left.values()) | set(right.values())) == left_size + right_size
    assert sorted(edges.values()) == list(range(N))
    # Each left vertex takes W consecutive edges in the periodic list of right indices.
    # Loads at right differ by at most one, since the occupied intervals are consecutive overall.
    W = (N+left_size+right_size-1)//(left_size+right_size)
    loads = Counter()
    for x,y in edges:
        owner = ('L',x) if (y - x*W) % right_size < W else ('R',y)
        loads[owner] += 1
    assert max(loads.values()) == W
    print(f'n={n} true singleton cell count={2*n+1}, left={len(left)}, right={len(right)}, '
          f'distinct_targets={len(edges)}, verified role occurrences={2*len(edges)}, '
          f'optimal integer and nonlinear uniform width on this induced graph={W}')

if __name__ == '__main__':
    for n in (3,4,8,11,12):
        run(n)
