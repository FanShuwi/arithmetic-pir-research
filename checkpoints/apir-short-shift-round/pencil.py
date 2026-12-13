"""Independent interpolation and rank tests for PENCIL. Standard Python."""
from itertools import product
from math import comb
from random import Random


def field(bits):
    global q, Q, E, mul, inv, powr
    q = bits
    Q = 1 << q
    E = range(Q)
    irr = (0,3,7,11,19,37,67)[q]
    mul = []
    for a in E:
        row = [0]
        x = a
        for _ in range(q):
            row += [y^x for y in row]
            x <<= 1
            if x >= Q:
                x ^= irr
        mul.append(row)
    inv = [0]+[mul[a].index(1) for a in range(1,Q)]
    powr = [[1] for _ in E]
    for a in E:
        for _ in range(Q*max(4,q)+1):
            powr[a].append(mul[a][powr[a][-1]])


def insert(basis, v):
    # Sparse Gaussian elimination. Leftmost nonzero coordinate pivots.
    while v:
        i = min(v)
        if i not in basis:
            scale = mul[inv[v[i]]]
            basis[i] = {j:scale[x] for j,x in v.items()}
            return True
        scale = mul[v[i]]
        for j,x in basis[i].items():
            y = v.get(j,0)^scale[x]
            if y:
                v[j] = y
            else:
                v.pop(j,None)
    return False


def bit(M,i,j,h):
    return (M >> (i*h+j)) & 1   # Input i, output j


def transpose(fam,p,h):
    return [sum(bit(M,i,j,h)<<(j*p+i) for i in range(p) for j in range(h)) for M in fam]


def equation(fam,p,h,d,need=False):
    # Solve (1) as relations among evaluations, no powers summed over points.
    cols = []
    for j in range(h):
        for k in range(d):
            cols.append({z*p+i:powr[z][k] for z in E for i in range(p)
                         if bit(fam[z],i,j,h) and powr[z][k]})
    for k in range(d+1):
        for i in range(p):
            cols.append({z*p+i:powr[z][k] for z in E if powr[z][k]})
    tab = {}
    row_count = p*Q
    relations = []
    for j,col in enumerate(cols):
        if need:
            col[row_count+j] = 1
        if j == len(cols)-p:
            old = len(tab)
        if not need:
            insert(tab,col)
            continue
        while col and (pivot:=min(col)) < row_count and pivot in tab:
            scale = mul[col[pivot]]
            for i,x in tab[pivot].items():
                y = col.get(i,0)^scale[x]
                if y:
                    col[i] = y
                else:
                    col.pop(i,None)
        if min(col) >= row_count:
            if j >= len(cols)-p:
                relations.append([col.get(i+row_count,0) for i in range(len(cols))])
        else:
            assert insert(tab,col)
    if need:
        assert len(relations) == p-(len(tab)-old)
        return relations
    return p-(len(tab)-old)


def dims(fam,p,h):
    # Moment rank increments in (4).
    a = [[] for _ in range(Q)]
    for i in range(p):
        for j in range(h):
            vals = [z for z in E if bit(fam[z],i,j,h)]
            for t in range(Q):
                w = 0
                for z in vals:
                    w ^= powr[z][t]
                if w:
                    a[t].append((i,j,w))
    f = [0]
    for d in range(1,Q):
        basis = {}
        for r in range(Q-d):
            rows = [{} for _ in range(p)]
            for k in range(d):
                for i,j,w in a[r+k]:
                    rows[i][h*k+j] = w
            n = len(basis)
            for row in rows:
                insert(basis,row)
        f.append(len(basis)-n)
    return f+[p]


def radius(fam,p,h,c):
    def rank(M):
        base = {}
        for i in range(p):
            insert(base,{j:1 for j in range(h) if bit(M,i,j,h)})
        return len(base)
    tab = [rank(M) for M in range(1<<(p*h))]
    for R in range(len(tab)):
        assert sum(p-tab[R^M] for M in fam) <= c


def check(fam,p,h,linear,compare,balls):
    f = dims(fam,p,h)
    assert f == sorted(f)
    if compare:
        assert all(equation(fam,p,h,d)==f[d] for d in range(Q+1))
    c = Q*p-sum(f[:-1])
    t = dims(transpose(fam,p,h),h,p)
    assert sum(t[:-1])==sum(f[:-1])
    if balls:
        radius(fam,p,h,c)
    if linear:
        for P,H,g in [(p,h,f),(h,p,t)]:
            v = Q*P-sum(g[:-1])
            assert v >= P
            if q >= 2:
                assert q*v >= 2*q*P-H
            if q >= 3:
                assert q*v >= 4*q*P-5*H
            for d in range(1,Q//2+1):
                assert q*g[d] <= ((d-1).bit_length()+1)*H
            if H and H%q==0 and P%(H//q)==0:
                j = P//(H//q)
                if 2<=j<=q:
                    assert q*v>=((1<<(j-1))+j-1)*H
    return c


def gen(cols):
    a = [0]
    for c in cols:
        a += [b^c for b in a]
    return a


def direct(fam,p,h):
    got = {}
    basis = []
    for d in range(1,Q+1):
        for coeff in equation(fam,p,h,d,True):
            if insert(got,{j:w for j,w in enumerate(coeff[-p:]) if w}):
                basis.append((d,coeff))
        if len(got)==p:
            break
    c = sum(d for d,_ in basis)
    assert c == check(fam,p,h,True,True,True)
    s = c//Q
    # Invert the Hasse map to get a single column of interpolation weights.
    pivots = {}
    for z in E:
        for j in range(s+1):
            row = {k:powr[z][k-j] for k in range(j,c+1)
                   if comb(k,j)&1 and powr[z][k-j]}
            row[c+1+(s+1)*z+j] = 1
            insert(pivots,row)
    assert c in pivots
    # At pivot c, no higher polynomial terms are left.
    weights = pivots[c]
    assert weights[c]==1 and min(weights)==c
    targets = []
    local = {}
    for Y in range(1<<h):
        one = []
        for u in range(1<<p):
            co = [1]
            for d,vec in basis:
                linear = [0]*(d+1)
                for i in range(h):
                    if (Y>>i)&1:
                        for k in range(d):
                            linear[k] ^= vec[i*d+k]
                for i in range(p):
                    if (u>>i)&1:
                        for k in range(d+1):
                            linear[k] ^= vec[d*h+k*p+i]
                r = [0]*(len(co)+d)
                for j,x in enumerate(co):
                    for k,y in enumerate(linear):
                        r[k+j] ^= mul[x][y]
                co = r
            ans = 0
            for z in E:
                at = 0
                for j in range(s+1):
                    w = weights.get(c+1+(s+1)*z+j,0)
                    for k in range(j,c+1):
                        if comb(k,j)&1:
                            at ^= mul[w][mul[co[k]][powr[z][k-j]]]
                local[z,Y,u] = at
                ans ^= at
            assert ans==co[c]
            one.append(ans)
        targets.append(one)
    assert all(t==targets[0] for t in targets)
    top = 0
    for x in one:
        top ^= x
    assert top
    # Directly check degree at fixed z,D, including every possible word D.
    for z in E:
        for D in range(1<<h):
            table = []
            for u in range(1<<p):
                Y = D
                for i in range(p):
                    if (u>>i)&1:
                        Y ^= (fam[z]>>(i*h))&((1<<h)-1)
                prod = [1]+[0]*s
                for d,vec in basis:
                    pol = [0]*(s+1)
                    for i in range(p+h):
                        if ((Y|(u<<h))>>i)&1:
                            for k in range(d+(i>=h)):
                                x = vec[i*d+k if i<h else d*h+k*p+i-h]
                                for j in range(min(k,s)+1):
                                    if comb(k,j)&1:
                                        pol[j] ^= mul[x][powr[z][k-j]]
                    new = [0]*(s+1)
                    for i,x in enumerate(prod):
                        for j in range(s+1-i):
                            new[i+j]^=mul[x][pol[j]]
                    prod = new
                at = 0
                for j,x in enumerate(prod):
                    at ^= mul[x][weights.get(c+1+z*(s+1)+j,0)]
                assert local[z,Y,u] == at
                table.append(at)
            for i in range(p):
                for u in range(1<<p):
                    if (u>>i)&1:
                        table[u]^=table[u^(1<<i)]
            assert all(not x or u.bit_count()<=s for u,x in enumerate(table))
    print('direct',q,p,h,'degrees',[d for d,_ in basis],'cost',c,'degree bound',s,
          'top coefficient',top,'point evaluations',Q<<(p+h))


def main():
    rng = Random(19281)
    for bits,p,h,mode in [(1,2,2,'linear'),(2,2,2,'zero'),(3,2,2,'linear'),(4,3,4,'sample')]:
        field(bits)
        lim = 1<<(p*h)
        hist = {}
        if mode=='zero':
            families = ([0]+list(x) for x in product(range(lim),repeat=Q-1))
        elif mode=='linear':
            families = (gen(x) for x in product(range(lim),repeat=q))
        else:
            families = ([rng.randrange(lim) for z in E] for _ in range(24))
        for j,fam in enumerate(families):
            c = check(fam,p,h,mode=='linear',j%239==0 or j<3,p*h<=4)
            hist[c] = 1+hist.get(c,0)
        print('q,p,h,mode',q,p,h,mode,'families',sum(hist.values()),'hist',sorted(hist.items()))
    for bits in range(1,6):
        field(bits)
        costs = []
        for j in range(1,q+1):
            fam = [sum(mul[z][1<<i]<<(q*i) for i in range(j)) for z in E]
            c = check(fam,j,q,True,False,False)
            assert c==(1<<j)-1
            costs.append((c,Q*(q-j)+c))
            if q==3 and j in (1,2,3):
                direct(fam,j,q)
                if j<q:
                    direct(transpose(fam,j,q),q,j)
        print('pack and transpose q',q,costs)


if __name__=='__main__':
    main()
