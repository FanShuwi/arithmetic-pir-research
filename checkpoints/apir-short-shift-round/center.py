"""Finite binary checks for CENTER. Matrices are packed column by column."""
from itertools import product
from random import Random


def bits(x):
    while x:
        y = x & -x
        yield y.bit_length()-1
        x ^= y


def apply(x, B):
    z = 0
    for i in bits(x):
        z ^= B[i]
    return z


def reduce_by(x, piv):
    while x and x.bit_length() in piv:
        x ^= piv[x.bit_length()]
    return x


def basis(seq):
    piv = {}
    for x in seq:
        r = reduce_by(x,piv)
        if r:
            piv[r.bit_length()] = r
    return list(piv.values())


def op(x,y,p):
    return sum(x<<(i*p) for i in bits(y))


def degree(row):
    a = list(row)
    for j in range((len(a)-1).bit_length()):
        for i in range(len(a)):
            if i>>j&1:
                a[i] ^= a[i^(1<<j)]
    return max((i.bit_count() for i,b in enumerate(a) if b),default=-1)


def decide(p,q,s,r,h,L):
    """Use truth tables, not the rank lower bounds. If unsatisfiable,
    recover a complete dual array and verify both degree constraints."""
    Y = range(1<<h)
    U,V = range(1<<p),range(1<<q)
    delta = [[apply(op(u,v,p),L) for v in V] for u in U]
    def t(u,v,y):
        return 1<<(u+(v<<p)+(y<<(p+q)))
    piv = {}
    def add(a):
        b = reduce_by(a,piv)
        if b:
            piv[b.bit_length()] = b
    for y,u in product(Y,U):
        for j in V:
            if j.bit_count()<=r:
                add(sum(t(u,v,y) for v in V if (v&j)==j))
    for d,v in product(Y,V):
        for i in U:
            if i.bit_count()<=s:
                add(sum(t(u,v,d^delta[u][v]) for u in U if (u&i)==i))
    top = sum(t(U[-1],V[-1],y) for y in Y)
    b = reduce_by(top,piv)
    if not b:
        return True
    witness = 1<<(b.bit_length()-1)
    for k,row in sorted(piv.items()):
        if (row&witness).bit_count()&1:
            witness |= 1<<(k-1)
    assert all(not (row&witness).bit_count()&1 for row in piv.values())
    assert (witness&top).bit_count()&1
    for u,y in product(U,Y):
        assert degree([int(bool(witness&t(u,v,y))) for v in V])<=q-r-1
    for v,d in product(V,Y):
        assert degree([int(bool(witness&t(u,v,d^delta[u][v]))) for u in U])<=p-s-1
    return False


def projection(m,k):
    # Standard basis modulo one specified nonzero kernel generator.
    j = (k&-k).bit_length()-1
    return [1<<i if i<j else k>>(j+1)<<j if i==j else 1<<(i-1)
            for i in range(m)]


def verify_saturation():
    for p,q,s,r in [(3,2,0,1),(2,3,1,0)]:
        count = [0]*3
        for k in range(1,1<<(p*q)):
            L = projection(p*q,k)
            assert not apply(k,L)
            assert not decide(p,q,s,r,p*q-1,L)
            rank = len(basis([(k>>(p*i))&((1<<p)-1) for i in range(q)]))
            count[rank] += 1
        print('saturation',p,q,'all one-dimensional kernels fail, by rank',count)
    for h in [0,1,2]:
        tally = [0,0]
        for L in product(range(1<<h),repeat=4):
            tally[int(decide(2,2,1,1,h,L))] += 1
        assert (tally[1]>0)==(h>0)
        print('2 by 2 h',h,'no yes',tally)


def verify_matching():
    checks = 0
    sizes = 0
    for p in range(1,7):
        for q in range(1,7):
            for s,r in product(range(p),range(q)):
                h=p+q-s-r-1
                if h>min(p,q):
                    continue
                sizes += 1
                allm = (1<<h)-1
                for J in range(1<<h):
                    if J.bit_count()<=r-q+h:
                        assert q-h+J.bit_count()<=r
                    else:
                        assert p-J.bit_count()<=s
                for u,v,y in product(range(1<<p),range(1<<q),range(1<<h)):
                    d=y^(u&v&allm)
                    total=0
                    for J in range(1<<h):
                        total ^= int((d&J)==J and (y|J)==allm)
                    total &= int((u|allm)==(1<<p)-1 and (v|allm)==(1<<q)-1)
                    assert total == int(u==(1<<p)-1 and v==(1<<q)-1)
                    checks += 1
    print('matching, parameter settings, all inputs',sizes,checks)


def constraint_system(H,prodmap):
    # Return independent elements of H lying in ker(prodmap).
    piv = {}
    out = []
    for x in H:
        v = prodmap(x)
        while v:
            j = v.bit_length()
            if j not in piv:
                piv[j] = (v,x)
                break
            z,t = piv[j]
            v ^= z
            x ^= t
        if not v:
            out.append(x)
    return out


def reduce_all(x,B):
    for y in B:
        if x^y < x:
            x ^= y
    return x


def construct(p,l,m,H):
    Q = 1<<l
    width = (1<<p)-1
    Delta=m*Q-p
    E = []
    labels = [[] for _ in range(Q)]
    for j in range(Delta):
        # Put the used row space into reduced form. Restrict the next
        # tensor to the complementary nonpivot columns.
        E = sorted(basis(E),reverse=True)
        forbidden = sum(1<<(x.bit_length()-1) for x in E)
        mask = op(forbidden,Q-1,p)
        next_H = constraint_system(H,lambda z:z&mask)
        K = next_H[j%len(next_H)]
        rows = [(K>>(p*i))&width for i in range(l)]
        A = basis(rows)
        d = len(A)
        indexes = {apply(x,A):x for x in range(1<<d)}
        Z = [sum(((indexes[y]>>i)&1)<<k for k,y in enumerate(rows)) for i in range(d)]
        assert len(basis(Z))==d
        for a in range(Q):
            if len(labels[a])==m:
                continue
            w = []
            for i in range(1,Q):
                v = i^a
                if len(labels[v])<m and len(basis(Z+[i]))==d and len(basis(w+[i]))>len(w):
                    w.append(i)
            if len(w)==d:
                break
        assert len(w)==d
        ztable = {apply(i,w):i for i in range(1<<d)}
        re = [ztable[z] for z in Z]
        comb = 0
        for i in range(d):
            x = apply(sum(1<<b for b,z in enumerate(re) if (z>>i)&1),A)
            E.append(x)
            labels[w[i]^a].append(x)
            comb ^= x
        labels[a].append(comb)
    for group in labels:
        while len(group)<m:
            x = next(1<<i for i in range(p) if len(basis(E+[1<<i]))>len(E))
            E.append(x)
            group.append(x)
    assert len(basis(E))==len(E)==p
    # A linear T exists iff every linear relation between the specified
    # inputs holds on the prescribed outputs modulo H.
    R = sorted(basis(H),reverse=True)
    graph=[]
    for v,L in enumerate(labels):
        assert len(basis(L))==m
        for x in L:
            graph.append(x | (reduce_all(op(x,v,p),R)<<p))
    assert len(basis(graph))==p


def verify_multiple():
    rnd = Random(20261213)
    count = 0
    for l,m in product(range(2,6),range(1,5)):
        for Delta in range(1,5):
            if (Delta-1)*(l+1)>=m*(1<<(l-1)):
                continue
            p=m*(1<<l)-Delta
            e=(Delta-1)*l*l+1
            for _ in range(3):
                H=[]
                while len(H)<e:
                    H=basis(H+[rnd.getrandbits(p*l)])
                construct(p,l,m,H)
                count += 1
    print('independently verified common linear maps, sampled kernels',count)


if __name__ == '__main__':
    verify_saturation()
    verify_matching()
    verify_multiple()
