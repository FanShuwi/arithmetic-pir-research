"""The bridge-based three-axis packet. Standard library only."""
from itertools import product

PIVOT = (2, 1, 0, 1, 2, 0, 0, 0)


def state(pattern, tested_key_matches):
    return 2 * pattern + int(tested_key_matches)


def compare(b):
    # The first 16 vertices belong to the right server.
    graph = [set() for _ in range(32)]
    for difference in range(1, 8):
        for a in range(8):
            if (a ^ b) & (7 ^ difference):
                continue
            c = a ^ difference
            u = state(a, not (difference & (1 << PIVOT[a])))
            v = 16 + state(c, not (difference & (1 << PIVOT[c])))
            graph[u].add(v)
            graph[v].add(u)
    root = state(b, True)
    reached = {root}
    queue = [root]
    while queue:
        v = queue.pop()
        for w in graph[v]:
            if w not in reached:
                reached.add(w)
                queue.append(w)
    assert 16 + root not in reached
    return sum(1<<i for i in reached if i < 16), sum(1<<(i-16) for i in reached if i >= 16)


def bit(mask, j, i, m):
    return (mask >> (j * m + i)) & 1


def pattern(mask, z, m):
    return sum(bit(mask, j, i, m) << j for j, i in enumerate(z))


def verify(m):
    words = list(product(range(m), repeat=3))
    cuts = [compare(b) for b in range(8)]
    samples = range(1 << (3*m)) if m <= 3 else [0,1,11,173,1643, (1<<(3*m))-1]
    checked = 0
    for mask in samples:
        rp = [pattern(mask, z, m) for z in words]
        width = sum(1 for a,j in enumerate(PIVOT) for i in range(m)
                    if bit(mask,j,i,m) == (a>>j)&1)
        assert width == 4*m
        for x in words:
            matching = sum(1 << (j*m + i) for j,i in enumerate(x))
            left = mask ^ (((1<<(3*m))-1) ^ matching)
            b = pattern(mask, x, m)
            rcut,lcut = cuts[b]
            for z,a in zip(words,rp):
                c = pattern(left,z,m)
                sr = state(a, z[PIVOT[a]] == x[PIVOT[a]])
                sl = state(c, z[PIVOT[c]] == x[PIVOT[c]])
                assert ((rcut >> sr)&1)-((lcut >> sl)&1) == (x==z)
                checked += 1
    print(f'm={m}: {len(words)} records, {len(samples)} complete right seeds, {checked} integer coefficients')


def four_axis():
    # Pick x=0000 and the common right mask containing ones only at the
    # alternative symbols for axes 0,1. Opposite mask agrees at all targets.
    x = (0,0,0,0)
    words = list(product(range(2),repeat=4))
    right = [z[0] + 2*z[1] for z in words]
    left = [4*z[2]+8*z[3] for z in words]
    db = [(-1)**sum(z) for z in words]
    assert db[0] == 1
    for rows in (right,left):
        for a in range(16):
            for j in range(4):
                for symbol in range(2):
                    assert sum(value for z,m,value in zip(words,rows,db)
                               if m==a and z[j]==symbol) == 0
    print('four axes: full signed unit-target witness zero in every possible one-pivot bin, both endpoints')


def mixed_four_axis():
    # The honest right mask tables are ordered by axis, then symbol.
    masks=((1,0,1),(0,1,0),(1,0,0),(0,1,0))
    words=list(product(range(3), repeat=4))
    def endpoints(target,z):
        a=tuple(masks[j][zj] for j,zj in enumerate(z))
        c=tuple(b ^ int(zj != xj) for b,zj,xj in zip(a,z,target))
        def observe(bits):
            return sum(b<<j for j,b in enumerate(bits)), sum((1-2*b)*zj for b,zj in zip(bits,z))%3
        ua,uc=observe(a),observe(c)
        ra=(ua[1]-sum((1-2*b)*xj for b,xj in zip(a,target)))%3
        rc=(uc[1]-sum((1-2*b)*xj for b,xj in zip(c,target)))%3
        assert (ra+rc)%3==0
        return ua,uc
    target=(0,0,0,0)
    path=((2,0,0,2),(2,1,1,2),(0,1,1,0))
    e=[endpoints(target,z) for z in (target,*path)]
    assert e[0][0]==e[1][0] and e[1][1]==e[2][1] and e[2][0]==e[3][0] and e[3][1]==e[0][1]
    bridges=0
    for target in words:
        graph={}
        u0,v0=endpoints(target,target)
        for z in words:
            if z==target: continue
            u,v=endpoints(target,z); u=('r',*u); v=('l',*v)
            graph.setdefault(u,[]).append(v); graph.setdefault(v,[]).append(u)
        root=('r',*u0); seen={root}; stack=[root]
        while stack:
            for other in graph.get(stack.pop(),[]):
                if other not in seen:
                    seen.add(other);stack.append(other)
        bridges += ('l',*v0) not in seen
    assert bridges==39
    print('four-axis signed checksum: tested 81 targets on one real mask, 39 bridges, 42 failures; explicit alternating rectangle confirmed')


if __name__ == "__main__":
    print('target mask  right cut  left cut')
    for b in range(8):
        right,left=compare(b)
        print(f'{b:03b}          {right:04x}       {left:04x}')
    for m in (2,3,5):
        verify(m)
    four_axis()
    mixed_four_axis()
