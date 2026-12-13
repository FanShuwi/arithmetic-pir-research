"""Two-row formal slots and their composition. Python 3.12, no packages."""
from functools import lru_cache
from itertools import product
from pathlib import Path
from carries import flip, sub, mul


def load_certificate(q):
    b = 3 + 2*q
    n = 2+b
    path = Path(__file__).with_name('row2' + str(q) + '.txt')
    source = [int(s) for s in path.read_text().split()]
    assert sorted(set(source)) == source
    T = set()
    for packed in source:
        assert 0 <= packed < (1 << (3*n))
        term = tuple((packed >> (n*j)) & ((1 << n)-1) for j in range(3))
        # Never impose a Boolean relation on a slot column.
        assert all(sum((m>>t) & 1 for m in term) == 1 for t in range(2, n))
        T.add(term)
    assert {t for t in T if t[0].bit_count() >= b-q} == {((1<<n)-4, 1, 2)}
    row = max(m.bit_count()+r.bit_count() for _,m,r in T)
    assert row <= 6+2*q
    for j in (1,2):
        residual = set()
        for term in T:
            for cut in sub(term[j]):
                if cut:
                    u = list(term)
                    u[0] |= cut
                    u[j] ^= cut
                    flip(residual, tuple(u))
        assert not residual
    print('formal slots 2', b, q, 'terms', len(T), 'max row', row,
          'leading 1 differences 0 0')
    return T


@lru_cache(None)
def cost(k, a, t):
    if not a:
        return k.bit_length()
    choices = [cost(k+1, a-1, t)]
    for j in range(1, t+1):
        choices.append((k+1).bit_length()+2*j-(j==1)+cost(1,a-1,t-j))
    return max(choices)


def one_row(i, j, slots, d):
    # Normalized monomials (point v mask, row C mask, exponents of A/X).
    assert len(slots) == 2*j+2
    r = 2*j+3
    t = [int(x.bit_count() >= j+2) for x in range(1 << r)]
    for p in range(r):
        for x in range(1 << r):
            if x >> p & 1:
                t[x] ^= t[x^(1<<p)]
    t[1] ^= 1
    vals = set()
    for u, v in enumerate(t):
        if v:
            exps = [0]*d
            exps[i] = sum(1 << h for k,h in enumerate(slots) if u>>(k+1)&1)
            flip(vals, ((1-(u&1)) << i, (u&1) << (d*i+i), tuple(exps)))
    return vals


def multiply(A, B):
    C = set()
    for v,c,e in A:
        for w,h,g in B:
            flip(C, (v|w,c|h,tuple(x+y for x,y in zip(e,g))))
    return C


def row_block(i, j, slots, d, tables):
    if i+1 == d:
        return one_row(i, j, slots[:2*j+2], d)
    if j <= 1:
        assert len(slots) == 3+2*j
        out = set()
        for v,C,D in tables[j]:
            exps = [0]*d
            for a,m in enumerate((C,D)):
                exps[i+a] = sum(1 << h for k,h in enumerate(slots) if m>>(k+2)&1)
            flip(out, ((v&3) << i, ((C&3) | ((D&3)<<d)) << (d*i+i), tuple(exps)))
        return out
    assert len(slots) == 4+2*j
    prev = set()
    out = set()
    for a in range(j+1):
        left = one_row(i,a,slots[:2*a+2],d)
        right = one_row(i+1,j-a,slots[2*a+2:],d)
        out ^= multiply(left ^ prev, right)
        prev = left
    return out


def composed(d,q,tables):
    b = d+cost(0,(d+1)//2,q)
    @lru_cache(None)
    def visit(i,k,p,t):
        if i>=d:
            return {(0,0,(0,)*d)}
        out = set()
        prev = set()
        for j in range(t+1):
            places = list(range(i, min(i+2,d)))+[p]
            if j:
                low = p+(k+1).bit_length()
                nxt = low+2*j-(j==1)
                places.extend(range(low,nxt+1))
                u = 1
            else:
                nxt = p
                u = k+1
            assert max(places)<b
            H = row_block(i,j,places,d,tables)
            out ^= multiply(H ^ prev, visit(i+2,u,nxt,t-j))
            prev = H
        return out
    return b, visit(0,0,d,q)


def check_polynomial(d,q,tables):
    b, H = composed(d,q,tables)
    m = (1<<b)-1
    assert all(sum(e)<=m for v,c,e in H)
    high = {a for a in H if sum(a[2]).bit_count()-a[0].bit_count() <= q}
    assert high == {(0,sum(1<<(d*i+i) for i in range(d)),(0,)*d)}
    row=max(c.bit_count()+sum(t.bit_count() for t in e) for v,c,e in H)
    assert row<=3*d+2*q
    # Independently check every row shift after clearing, as a polynomial in X,A.
    for i in range(d):
        mask = ((1<<d)-1)<<(i*d)
        diff = set(H)
        for v,c,e in H:
            for mov in sub(c & mask):
                for a in sub(e[i]):
                    ee=e[:i]+(a,)+e[i+1:]
                    # Implicit X-exponent m-sum(ee) increases by e[i]-a.
                    flip(diff,(v|(mov>>(i*d)),c^mov,ee))
        assert not diff
    print('composition',d,q,'width',b,'terms',len(H),'max row',row,
          'all high terms',len(high),'all differences zero')
    return b,H


def gf_check(b,H):
    # Special cases d=2, b=3 and b=5. Binary variables enumerated in bit slices.
    assert b in (3,5)
    poly = {3:0b1011,5:0b100101}[b]
    q = 1<<b
    op = [[mul(a,b,poly) for b in range(q)] for a in range(q)]
    assert all(set(line)==set(range(q)) for line in op[1:])
    pows = []
    for j in range(q):
        row = [1]
        for _ in range(1,q):
            row.append(op[row[-1]][j])
        pows.append(row)
    truth = {(v,c):sum(1<<i for i in range(64)
                       if ((v|(c<<2)) & i) == (v|(c<<2)))
             for v in range(4) for c in range(16)}
    perm = [[(i&3) | (((i>>2) ^ ((i&3)<<(2*r))) << 2)
             for i in range(64)] for r in (0,1)]
    grid = {}
    # Bit 0 of the output in the basis 1,g,..., as used by the protocol.
    for a,h,x in product(range(q),repeat=3):
        z=0
        for v,c,(i,j) in H:
            z^=(op[pows[x][q-1-i-j]][op[pows[a][i]][pows[h][j]]]&1)*truth[v,c]
        grid[a,h,x]=z
    count=0
    for (a,h,x),z in grid.items():
        for r,(aa,hh) in enumerate(((a^x,h),(a,h^x))):
            t = grid[aa,hh,x]
            assert sum(((t>>p)&1)<<i for i,p in enumerate(perm[r]))==z
            count+=64
    print('GF',q,'including X=0, projected full shift checks',count)


def main():
    T = [load_certificate(i) for i in (0,1)]
    for g in range(1,71):
        for t in range(51):
            z=cost(0,g,t)
            assert 7*z<=2*g+22*t+13
            if not t:
                assert z==g.bit_length()
    print('budgets',70*51,'checked')
    for d,q in [(1,0),(2,0),(2,1),(2,2),(3,0),(3,1),(4,0),(4,1),(5,0),(6,0)]:
        b,H=check_polynomial(d,q,T)
        if d==2 and q<=1:
            gf_check(b,H)
    print('PASS')


if __name__ == '__main__':
    main()
