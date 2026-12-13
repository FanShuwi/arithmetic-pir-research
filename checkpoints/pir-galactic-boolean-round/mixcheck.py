"""Verify the complete finite protocol without a linear programming library."""
from itertools import permutations
from collections import defaultdict
from pathlib import Path


def rank(rows):
    d = {}
    for a in rows:
        while a and a.bit_length() in d:
            a ^= d[a.bit_length()]
        if a:
            d[a.bit_length()] = a
    return len(d)


def bank(q):
    n = len(q)//2
    # A cofactor row for each possible location of a final-row 1.
    rows = [0]*(2*n)
    for z in range(1 << n):
        cols = [2*j + ((z >> j) & 1) for j in range(n)]
        for c in cols:
            if rank(q[i] for i in cols if i != c) == n-1:
                rows[c] |= 1 << z
    span = {0:0}
    basis = []
    for a in rows:
        if a in span:
            continue
        m = 1 << len(basis)
        basis.append(a)
        span.update({b ^ a: v | m for b,v in span.items()})
    assert len(basis) <= n+1
    for f,v in span.items():
        out = 0
        for j,b in enumerate(basis):
            if v >> j & 1:
                out ^= b
        assert out == f
    return basis,span


def reindex(p):
    return tuple(sum(((z>>j)&1)<<d for j,d in enumerate(p))
                 for z in range(1 << len(p)))


def lookup(mapping):
    tables = []
    for j in range(0,32,8):
        t = [0]
        for i in mapping[j:j+8]:
            t += [k | (1 << i) for k in t]
        tables.append(t)
    a,b,c,d = tables
    return lambda w:a[w&255]|b[(w>>8)&255]|c[(w>>16)&255]|d[w>>24]


def verify():
    lines = iter(Path(__file__).with_name("mix5.txt").read_text().splitlines())
    n,h,weight = map(int,next(lines).split())
    assert (n,h,weight)==(5,4,6)
    N = 1 << n
    perms = [reindex(p) for p in permutations(range(n))]
    shifts = [tuple(x ^ y for x in range(N)) for y in range(N)]
    H = [tuple(a ^ b for a in p) for p in perms for b in range(N)]
    ID = {g:i for i,g in enumerate(H)}
    assert len(ID) == 3840
    shift = [lookup(p) for p in shifts]
    reorder = [lookup(p) for p in perms]
    ports = defaultdict(list)
    entries = {}
    roles = []
    allbanks = set()
    for j in range(h):
        fields = next(lines).split()
        assert fields[0]=="matrix" and len(fields)==12
        count = int(fields[1])
        q = list(map(int,fields[2:]))
        assert count in (1,2) and all(0 <= a < 16 for a in q)
        rows, span = bank(q)
        assert len(rows)==6
        copies = range(len(roles),len(roles)+count)
        roles.extend([j]*count)
        for x in range(N):
            data = next(lines).split()
            assert int(data[0])==x and len(data)==count+1
            want = [int(t,16) for t in data[1:]]
            missing = set(want)
            avail = {}
            for f in span:
                s = shift[x](f)
                for idx,p in enumerate(reorder):
                    v = p(s)
                    if v in missing:
                        avail[v] = f,idx,span[f]
                        missing.remove(v)
                    if not missing:
                        break
                if not missing:
                    break
            assert not missing
            for c,v in zip(copies,want):
                ports[v].append((c,x))
                entries[c,x] = avail[v]
        # Each reply is indexed by its span. Count even accidental equalities.
        for perm in reorder:
            vals = [perm(row) for row in span]
            for sh in shift:
                allbanks.add(tuple(sorted(map(sh,vals))))
        print("template",j,"copies",count,"rank",len(rows),
              "cumulative distinct names",len(allbanks))
    assert next(lines,None) is None and len(roles)==weight
    assert len(allbanks)==len(H)*h
    assert len(entries)==N*weight
    mate = {}
    for v,block in ports.items():
        assert (v^1) in ports and len(ports[v^1])==len(block)
        for a,b in zip(block,ports[v^1]):
            mate[a] = b
    assert len(mate)==len(entries)
    print("directions",len(ports),"slots",len(entries),"unordered pairs",len(mate)//2)
    moves = {}
    for (c,x),(c2,y) in mate.items():
        assert mate[c2,y]==(c,x)
        f,p,a = entries[c,x]
        g,q,b = entries[c2,y]
        inv = tuple(perms[q].index(k) for k in range(N))
        move = tuple(y^inv[perms[p][z^x]] for z in range(N))
        assert move in ID and move[x]==y
        # f(z)+g(move(z)) is the index unit, on the entire domain.
        assert all(((f>>z)^(g>>move[z]))&1 == (z==x) for z in range(N))
        moves[c,x] = c2,move

    # Test the actual seed permutations on all targets, reusing group products.
    composites = {s:[ID[tuple(map(s.__getitem__,g))] for g in H]
                  for _,s in moves.values()}
    L = len(H)
    for i in range(N):
        dst = bytearray(L*weight)
        for c in range(weight):
            for j,g in enumerate(H):
                c2,s = moves[c,g[i]]
                idx = c2*L + composites[s][j]
                assert not dst[idx]
                dst[idx] = 1
        assert all(dst)
    u = (h*L-1).bit_length()
    print("targets",N,"seeds per target",weight*L,"verified runs",N*weight*L)
    print("uploads",u,u,"downloads",6,6,"total",2*u+12)
    fixed = bank([1,4,2,9,4,5,8,0,3,0])[1]
    print("same-template winner orbit",len({
        tuple(sorted(sh(p(w)) for w in fixed)) for p in reorder for sh in shift}))



def perturbations():
    tables = []
    for data in (['0111','1001','1100','1000'],['0111','1011','1000','1000']):
        columns = [1<<i for i in range(4)] + [
            sum(int(row[j])<<i for i,row in enumerate(data)) for j in range(4)]
        def table(cols):
            return sum(1<<x for x in range(16) if
                       rank(cols[j+4*((x>>j)&1)] for j in range(4))==4)
        t = table(columns)
        tables.append(t)
        subspace = [t]
        for c in range(8):
            for r in range(4):
                other = columns.copy()
                other[c] ^= 1<<r
                subspace.append(t ^ table(other))
        enlarged = rank(subspace+[1<<15])
        assert enlarged==rank(subspace)+1
        print('principal table',hex(t),'rank with perturbations',rank(subspace),
              'with target',enlarged)
    assert tables[0]^tables[1]==1<<15

if __name__ == "__main__":
    verify()
    perturbations()
