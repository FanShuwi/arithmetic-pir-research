"""Verify three new orbit certificates and the shared-position accounting."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from pathlib import Path
from random import Random
from carries import sub, flip, mul


ABC = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/'


def parse(line):
    assert len(line) == 6
    a = 0
    for c in line:
        a = 64*a+ABC.index(c)
    return a


def orbit(a,d,b):
    # A row change rotates both the low d columns and the d row masks.
    n = d+b
    mask = (1<<n)-1
    parts = (7,) if d == 2 else ((3,1) if b == 4 else (3,3))
    for cuts in product(*[range(z) for z in parts]):
        for shift in range(3 if d == 3 else 1):
            out = 0
            for r in range(1+d):
                c = (a>>(n*r))&mask
                z = c&((1<<d)-1)
                changed = ((z<<shift)|(z>>(d-shift)))&((1<<d)-1)
                start = d
                for length,h in zip(parts,cuts):
                    u = (c>>start)&((1<<length)-1)
                    changed |= (((u<<h)|(u>>(length-h)))&((1<<length)-1))<<start
                    start += length
                rr = (r-1+shift)%d+1 if r else 0
                out |= changed << (rr*n)
            yield out


def certificate(d,b,j,count):
    path = Path(__file__).with_name('row'+str(d)+str(j)+'.txt')
    words = [parse(s) for s in path.read_text().splitlines()]
    assert words == sorted(set(words))
    n = d+b
    mask = (1<<n)-1
    lead = ((1<<b)-1)<<d
    lead |= sum(1<<((i+1)*n+i) for i in range(d))
    terms = set()
    for a in words:
        assert a < 1<<((d+1)*n)
        cyc = set(orbit(a,d,b))
        assert min(cyc) == a
        assert terms.isdisjoint(cyc)
        terms |= cyc
    assert len(terms) == count
    assert {a for a in terms if (a&mask).bit_count() >= b-j} == {lead}
    top = max((a>>n).bit_count() for a in terms)
    assert top <= 3*d+2*j
    # A slot must be in exactly one mask before any shifts are taken.
    for c in range(d,n):
        col = sum(1<<(c+n*i) for i in range(d+1))
        assert all((a&col).bit_count()==1 for a in terms)
    for r in range(1,d+1):
        diff = set()
        for a in terms:
            bitrow = (a>>(r*n))&mask
            for move in sub(bitrow):
                if move:
                    flip(diff, (a^(move<<(r*n))) | move)
        assert not diff
    print('formal',d,b,j,'orbits',len(words),'terms',len(terms),
          'row_degree',top,'one leading term and all differences zero')
    return terms


def small_field(terms):
    # b=6, F64 modulo T^6+T+1, all 2^12 binary low coordinates together.
    gf = [[mul(x,y,67) for y in range(64)] for x in range(64)]
    assert all(set(row) == set(range(64)) for row in gf[1:])
    table = [[1] for x in range(64)]
    for x in range(64):
        for j in range(63):
            table[x].append(gf[x][table[x][-1]])
    basis = [sum(1<<i for i in range(4096) if i>>j&1) for j in range(12)]
    cache = []
    for q in range(4096):
        mask = (1<<4096)-1
        for j in range(12):
            if q>>j&1:
                mask &= basis[j]
        cache.append(mask)
    groups = defaultdict(int)
    for a in terms:
        v = [(a>>(9*i))&511 for i in range(4)]
        code = sum((y&7)<<(3*i) for i,y in enumerate(v))
        groups[tuple(y>>3 for y in v)] ^= cache[code]
    def evaluate(values):
        out = 0
        for (j,k,l,t),fn in groups.items():
            # Projection to the constant bit after cleared substitution.
            w = gf[gf[table[values[0]][j]][table[values[1]][k]]][
                  gf[table[values[2]][l]][table[values[3]][t]]]
            if w&1:
                out ^= fn
        return out
    rng=Random(3101)
    checked=0
    for x in (0,1,2,3,7,13,19,63):
        point=[x]+[rng.randrange(64) for _ in range(3)]
        v=evaluate(point)
        for row in (1,2,3):
            other=point.copy()
            other[row]^=x
            w=evaluate(other)
            for i in range(4096):
                shifted=i^((i&7)<<(3*row))
                assert ((v>>i)^(w>>shifted))&1 == 0
                checked+=1
    print('F64 including zero, 8 point/row tuples, all 4096 v,C',
          'projected row shifts',checked)


def interior(j):
    assert j > 0
    return (1 if j==1 else 4 if j==2 else 2*j+1)


@lru_cache(None)
def width(k,g,t):
    if not g:
        return k.bit_length()
    return max([width(k+1,g-1,t)] + [
        (k+1).bit_length()+interior(j)+width(1,g-1,t-j)
        for j in range(1,t+1)])


def paths(g,q):
    if not g:
        yield ()
        return
    for j in range(q+1):
        for s in paths(g-1,q-j):
            yield (j,)+s


def footprints():
    # Keep the largest possible epsilon for each sum of selected exponents.
    # Permit every pattern satisfying the slot bound, even absent monomials.
    count=0
    for g in range(1,5):
        for q in range(4):
            for js in paths(g,q):
                if sum(js)!=q:
                    continue
                p,k=0,0
                states={0:0}
                for idx,j in enumerate(js):
                    def slots(t):
                        if not t:
                            return [p]
                        u=p+(k+1).bit_length()
                        return [p]+list(range(u,u+interior(t)+1))
                    last=idx+1==g
                    local={}
                    for t in ([j] if last or j==0 else [j-1,j]):
                        pos=slots(t)
                        for sel in sub((1<<len(pos))-1):
                            v=sum(1<<u for i,u in enumerate(pos) if sel>>i&1)
                            # epsilon minus the number of private bits,
                            # bounded by the formal order of the error.
                            m=sel.bit_count()-(t+1)
                            local[v]=max(local.get(v,-100),m)
                    if not last and not j:
                        local[0]=0
                    new={}
                    for a,r in states.items():
                        for b,s in local.items():
                            new[a+b]=max(new.get(a+b,-1000),r+s)
                    states=new
                    p=slots(j)[-1]
                    k=1 if j else k+1
                for a,r in states.items():
                    assert a < 1<<width(0,g,q)
                    assert a.bit_count()-r >= q+1
                    count+=1
    print('shared-slot integer sums checked',count)


def main():
    certificate(2,7,2,5020)
    certificate(3,4,0,7132)
    small_field(certificate(3,6,1,317212))
    for g in range(1,71):
        for q in range(51):
            assert 10*width(0,g,q) <= 3*g+18+31*q
    print('widths checked',70*51)
    footprints()
    print('PASS')


if __name__ == '__main__':
    main()
