"""PGL two-point queries. Only Python 3, exhaustive N=65, binary-linear packing."""
from itertools import combinations
from math import comb
from hashlib import sha256

m = 3
n = 2*m
q = 1 << n
M = q-1
INF = q
P = list(range(q+1))
MOD = 0b1000011  # X^6 + X + 1


def multiply(x, y):
    r = 0
    while y:
        if y & 1:
            r ^= x
        x <<= 1
        if x >= q:
            x ^= MOD
        y >>= 1
    return r


mul = [[multiply(a,b) for b in range(q)] for a in range(q)]
def power(a, i):
    b = 1
    for _ in range(i):
        b = mul[a][b]
    return b


pw = [[power(a, i) for i in range(q)] for a in range(q)]
assert len(set(pw[2][:-1])) == M
inv = [0] + [pw[a][M-1] for a in range(1,q)]
assert all(mul[i][inv[i]] == 1 for i in range(1,q))
w = min(i for i in range(2, q) if pw[i][3] == 1)
w2 = mul[w][w]
assert w ^ w2 == 1


def lin(p, z):
    if p == INF:
        return int(z != INF)
    return 1 if z == INF else p ^ z


L = [[lin(a,z) for z in P] for a in P]


def dist(k, half=m):
    v = [sum(k >> i & 1 for i in range(j, 2*half, 2)) for j in range(2)]
    return sum(min(s,half-s) for s in v)


def counts(half, h):
    return sum(comb(half,i)*comb(half,j) for i in range(half+1)
               for j in range(half+1)
               if min(i,half-i)+min(j,half-j) <= h)


def exps(bound):
    return tuple(k for k in range(q) if dist(k) <= bound)


EL, ER = map(exps, (m//2,m//2-1))
ALL = (1 << (q+1))-1
pairs = list(combinations(P, 2))
number = {a:i for i,a in enumerate(pairs)}


def extension_coeff(k, a, b):
    """Coefficients of (Y+aH)^k (Y+bH)^(M-k) in Y^i H^(M-i)."""
    v = [1]
    for j in range(n):
        u = pw[a if k >> j & 1 else b][1 << j]
        v = [mul[u][t] for t in v] + v
    return v


def universal():
    """Solve normalized homogeneous identity at all q coefficients exactly."""
    cols = [([int(i==k) for i in range(q)], (0,k)) for k in EL]
    cols += [(extension_coeff(k,w,w2),(1,k)) for k in ER]
    A = [list(row)+[1] for row in zip(*(c for c,_ in cols))]
    h = 0
    piv = []
    for j in range(len(cols)):
        t = next((i for i in range(h,q) if A[i][j]), None)
        if t is None:
            continue
        A[h],A[t] = A[t],A[h]
        A[h] = [mul[inv[A[h][j]]][b] for b in A[h]]
        for i in range(q):
            if i != h and A[i][j]:
                A[i] = [x^mul[A[i][j]][y] for x,y in zip(A[i],A[h])]
        piv.append(j)
        h += 1
    assert all(not A[i][-1] for i in range(h,q))
    out = [(cols[j][1], A[i][-1]) for i,j in enumerate(piv) if A[i][-1]]
    v = [0]*q
    for (s,k), c in out:
        f = extension_coeff(k,w,w2) if s else [int(i==k) for i in range(q)]
        for j,x in enumerate(f):
            v[j] ^= mul[c][x]
    assert v == [1]*q
    for lowL in range(-1, 2*(m//2)):
        lowR = 2*(m//2)-2-lowL
        a = [min(lowL+1,m//2),max(0,lowL+1-m//2)]
        # Three digits in each class. Tests annihilate X,H, X+wH, X+w2H.
        kills = {}
        for j in (0,1):
            vals = ([0,INF]*a[j]+[w,w2]*(m//2-a[j])+[0]*(m%2))
            for t,v in enumerate(vals):
                kills[2*t+j] = v
        def val(k, left):
            for l in range(n):
                v = (0 if k>>l&1 else INF) if left else (w if k>>l&1 else w2)
                if v == kills[l]:
                    return 0
            return 1
        assert all(1 != v for v in kills.values())
        assert not any(val(k,True) for k in exps(lowL))
        assert not any(val(k,False) for k in exps(lowR))
    print("dual obstructions checked",2*(m//2)+1)
    print("normalized polynomial coefficients",q,"columns",len(cols),"rank",h,"used",len(out))
    return out


def cycles(B):
    seen = set()
    for k in B:
        if k in seen:
            continue
        l = []
        j = k
        while j not in seen:
            seen.add(j)
            l.append(j)
            j = j if j == M else 2*j % M
        assert j == k
        yield tuple(l)
    assert seen == set(B)


def subbasis(d):
    sub = [i for i in range(q) if pw[i][1<<d] == i] if d<n else list(range(q))
    assert len(sub) == 1<<d
    b = []
    span = {0}
    for a in sub:
        if a not in span:
            span |= {x^a for x in span}
            b.append(a)
    C = [0]
    for j,a in enumerate(b):
        C += [x^a for x in C]
    assert len(b)==d and set(C)==set(sub)
    return b,{x:j for j,x in enumerate(C)}


# Each entry describes a coordinate on one field-valued mask.
def layout(B):
    rows = []
    dec = {}
    for cyc in cycles(B):
        d = len(cyc)
        base, co = subbasis(d)
        start = len(rows)
        for h in range(d):
            rows.append((cyc[0],co,h))
        for i,k in enumerate(cyc):
            dec[k] = [sum((mul[c][pw[v][1<<i]] & 1) << (start+j)
                          for j,v in enumerate(base)) for c in range(q)]
    assert len(rows)==len(B)
    return rows, dec


def measurement(A, layout_rows, parity):
    """Binary coefficient vectors on all records. No target or other input."""
    a,b = A
    table = {}
    rows = []
    for k, co, h in layout_rows:
        if k not in table:
            table[k] = [co[mul[pw[L[a][z]][k]][pw[L[b][z]][M-k]]] for z in P]
        rows.append(sum((c >> h & 1)<<z for z,c in enumerate(table[k])))
    if parity:
        rows.append(ALL)
    return rows


def xor_by_mask(mask, data):
    r = 0
    while mask:
        t = mask & -mask
        r ^= data[t.bit_length()-1]
        mask ^= t
    return r


def ratio_map(A):
    a,b = A
    return tuple(mul[L[a][x]][inv[L[b][x]]] if x!=b else INF for x in P)


def swap_map(A):
    norm = ratio_map(A)
    assert sorted(norm)==P
    back = {k:i for i,k in enumerate(norm)}
    recs = []
    for x in P:
        if x in A:
            recs.append((A,None))
            continue
        s = norm[x]
        c,d = mul[w][s],mul[w2][s]
        a,b = back[c], back[d]
        B = tuple(sorted((a,b)))
        # L_A0 + c L_A1 = u L_a, similarly for d, in that order
        scales = []
        for z,h in [(a,c),(b,d)]:
            k = 0 if z == INF else INF
            u = L[A[0]][k] ^ mul[h][L[A[1]][k]]
            assert u
            scales.append(u)
        recs.append((B, (s,scales[0],scales[1],a>b)))
    return recs


def decoder(i,x,rec,dl,dr,identity):
    A = pairs[i]
    left = 1 << len(EL)
    right = 0
    if x in A:
        return left ^ dl[M if x==A[0] else 0][1],right
    s,u,v,flip = rec
    for (j,k),c in identity:
        if not j:
            left ^= dl[k][mul[c][pw[s][M-k]]]
        else:
            coef = mul[c][mul[pw[u][k]][pw[v][M-k]]]
            right ^= dr[M-k if flip else k][coef]
    return left,right


def check():
    identity = universal()
    ll,dl = layout(EL)
    lr,dr = layout(ER)
    print("q",q,"w",w,"w^2",w2,"IDs",len(pairs),"input bits per side",(len(pairs)-1).bit_length())
    print("power orbits L",list(cycles(EL)),"R",list(cycles(ER)))
    data = [sha256(("db/"+str(x)).encode()).digest()[0]&7 for x in P]
    print("GF8 values",''.join(str(a) for a in data))
    tests_l = [measurement(A,ll,True) for A in pairs]
    tests_r = [measurement(A,lr,False) for A in pairs]
    replies_l = [[xor_by_mask(row,data) for row in tests] for tests in tests_l]
    replies_r = [[xor_by_mask(row,data) for row in tests] for tests in tests_r]
    maps = [swap_map(A) for A in pairs]
    loops = 0
    hashes = sha256()
    for x in P:
        images = []
        for i,T in enumerate(maps):
            B, rec = T[x]
            j = number[B]
            assert maps[j][x][0] == pairs[i]
            loops += (i==j)
            images.append(j)
            left,right = decoder(i,x,rec,dl,dr,identity)
            l = xor_by_mask(left,tests_l[i])
            r = xor_by_mask(right,tests_r[j])
            assert l^r == 1<<x
            y = xor_by_mask(left,replies_l[i])
            z = xor_by_mask(right,replies_r[j])
            assert y^z == data[x]
            hashes.update(f"{i}/{x}/{j}/{left}/{right}\n".encode())
            if i==713 and x in (11,INF,pairs[i][0]):
                print("target",x,"queries",i,pairs[i],j,B,
                      "replies",''.join(map(str,replies_l[i])),''.join(map(str,replies_r[j])),
                      "decoder",hex(left),hex(right),"parts",y,z,"got",y^z)
        assert sorted(images)==list(range(len(pairs)))
    print("TV L=R=0 error=0 matchings",len(P),"loops",loops,
          "edges",len(P)*len(pairs),"units",len(P)**2*len(pairs),"digest",hashes.hexdigest())
    for half in (2,3,4,5,8,16,32,64):
        N = (1 << (2*half))+1
        U = (comb(N,2)-1).bit_length()
        V = counts(half,half//2)+1
        W = counts(half,half//2-1)
        print("n",2*half,"N",N,"U",U,"V",V,W,"bit",2*U+V+W,
              "GF8 raw",2*U+3*(V+W),"words",2*((U+2)//3)+V+W)


if __name__=='__main__':
    check()
