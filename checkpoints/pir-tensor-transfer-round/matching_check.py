"""Finite checks for MATCHING.md. No third-party packages."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb


def expansion(neighbours):
    n = len(neighbours)
    masks = [sum(1 << x for x in row) for row in neighbours]
    low = n
    for s in range(1, n//2 + 1):
        for S in combinations(range(n),s):
            all_n = 0
            for z in S:
                all_n |= masks[z]
            size = all_n.bit_count()
            assert 2*size >= 3*s
            low = min(low,Q(size,s))
    return low


def perfect(graph):
    reps = len(graph)//16
    use = {}

    def add(a, seen):
        for b in graph[a]:
            if b in seen:
                continue
            seen.add(b)
            if b not in use or add(use[b],seen):
                use[b] = a
                return True
        return False

    if not all(add(a,set()) for a in range(len(graph))):
        return None
    perm = [0]*len(graph)
    for b,a in use.items():
        perm[a] = b
    assert Counter(perm) == Counter(range(16*reps))
    return perm


def check_packets():
    n = 16
    h = 32
    # A fixed magnifier. Arithmetic modulo n. No dependence on i.
    shifts = (0,1,2,4,7,8,11)
    plus = [[(z+c)%n for c in shifts] for z in range(n)]
    minus = [[(z-c)%n for c in shifts] for z in range(n)]
    print('min expansions',expansion(plus),expansion(minus))
    ndb = 4
    def flag_a(a,i):
        return (a+3*i)%16 < 8
    def flag_b(b,i):
        return (b+5*i)%32 < 14
    def good(a,b,i):
        return flag_a(a,i) == flag_b(b,i)
    def mask(db,i):
        return (db >> ((i+1)%ndb)) & 1
    def AA(a,db):
        return [mask(db,j)*flag_a(a,j) for j in range(ndb)]
    def BB(b,db):
        return [mask(db,j)*flag_b(b,j) ^ (db>>j & 1) for j in range(ndb)]

    reference = {}
    tests = 0
    for i in range(ndb):
        def flow(a,b):
            return (Q(1,16*(16 if flag_a(a,i) else 18))
                    if good(a,b,i) else 0)
        loads = [n*sum(flow(a,b) for b in range(h)) for a in range(n)]
        loads += [h*sum(flow(a,b) for a in range(n)) for b in range(h)]
        assert min(loads) == Q(7,8) and max(loads) == 1
        assert perfect([[b for b in range(h) if good(z//2,b,i)]
                        for z in range(h)]) is None
        table = {(a,b): [d for d,a0 in enumerate(plus[a]) if good(a0,b,i)]
                 for a in range(n) for b in range(h)}
        perm = perfect([[b for b in range(h) if table[z//2,b]] for z in range(h)])
        assert perm is not None
        for db in range(1<<ndb):
            views = (Counter(),Counter())
            for seed,b in enumerate(perm):
                a = seed // 2
                answers = tuple(tuple(AA(z,db)) for z in plus[a])
                reply = tuple(BB(b,db))
                views[0][a,answers] += 1
                views[1][b,reply] += 1
                assert (answers[table[a,b][0]][i] ^ reply[i]) == (db>>i & 1)
                tests += 1
            assert views == reference.setdefault(db,views)
    print('original Hall failures',ndb,'new pairs per target',h,
          'all decoded',tests,'complete views equal on',len(reference),'inputs')


def boundaries():
    # Check a few of the conservative numerical inequalities without logarithm rounding.
    assert 100*6**5*3**48 < 4**48
    assert Q(12,2**15) < Q(7,100)**2 * Q(29,100)**2
    assert Q(968,1000)/Q(9,10)-Q(1,16) > 1
    assert 1 - 32*(Q(1,65536)+Q(1,1024)) > Q(968,1000)
    assert Q(31,32)*Q(9,10) > Q(85,100)
    assert Q(33,32)/(1-Q(1,1024)) < Q(104,100)
    for t in [2,3,5]:
        sets = [frozenset(x) for x in combinations(range(2*t), t)]
        hitting = min(k for k in range(1,2*t+1)
                      if any(all(set(L) & S for S in sets)
                             for L in combinations(range(2*t), k)))
        assert hitting == t+1
        print('labels',comb(2*t,t),'minimum certified packet size',hitting)


if __name__ == '__main__':
    boundaries()
    check_packets()
