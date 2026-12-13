"""Prime reply, auxiliary projective directions, no extra orbit factor on wires."""
from collections import Counter
from itertools import combinations,product
from math import comb,prod
from random import Random


def dot(a,b,q):
    return sum(x*y for x,y in zip(a,b)) % q


def vec(a,u,q):
    return tuple(a*x % q for x in u)


def addvec(a,b,q):
    return tuple((x+y) % q for x,y in zip(a,b))


def inverse(basis,q):  # list of columns, inverse in rows
    n = len(basis)
    a = [list(row)+[int(i==j) for j in range(n)]
         for i,row in enumerate(zip(*basis))]
    for i in range(n):
        h = next((j for j in range(i,n) if a[j][i]),None)
        if h is None:
            return None
        a[i],a[h] = a[h],a[i]
        a[i] = list(vec(pow(a[i][i],-1,q),a[i],q))
        for j in range(n):
            if j != i:
                a[j] = list(addvec(a[j],vec(-a[j][i],a[i],q),q))
    return tuple(tuple(row[n:]) for row in a)


def rays(p,q):
    return [(1,i) for i in range(min(q,2*p-2))]+[(0,1)]*(2*p-2-q)


def mass(p,q):
    assert q+1 >= 2*p-2 and all(pow(q,i,p)!=1 for i in range(1,p-1))
    return comb(2*p-2,p)*q**(2*(p-2))*prod(q**(p-2)-q**i for i in range(p-2))


def lifts(p,q):
    R = rays(p,q)
    assert len(R) == 2*p-2
    U = [[a+b for b in product(range(q),repeat=p-2)] for a in R]
    for leaves in combinations(U,p):
        for B in product(*leaves):
            V = inverse(B,q)
            if V is not None:
                yield tuple(zip(B,V))


def complete(p,q):
    R = rays(p,q)
    n = mass(p,q)
    assert n % p
    rng = Random(p*q+9)
    checks = 0
    for _ in range(3):
        while True:
            B = [a+tuple(rng.randrange(q) for _ in range(p-2)) for a in rng.sample(R,p)]
            V = inverse(B,q)
            if V:
                break
        for i,j in combinations(range(p),2):
            nonpair = set(range(p))-{i,j}
            unused = [a for a in R if not any(a == B[k][:2] for k in nonpair)]
            assert len(unused) == p
            w = inverse([B[i][:2],B[j][:2]],q)
            L = [addvec(vec(dot(w[0],a,q),B[i],q),vec(dot(w[1],a,q),B[j],q),q)
                 for a in unused]
            actual = 0
            for u,v in combinations(L,2):
                BB = B[:]
                BB[i],BB[j] = u,v
                VV = inverse(BB,q)
                assert all(V[k]==VV[k] for k in nonpair)
                actual += 1
                checks += 1
            assert actual == comb(p,2) and actual%p==0
    print('p q total bases mod p completions checked',p,q,n,n%p,checks)


def digits(i):
    return [i//3**j%3 for j in range(4)]


def to_int(d):
    return sum((x%3)*3**i for i,x in enumerate(d))


def fm(a,b):
    # In F_3[W] modulo Phi_5(W), pool coefficients first modulo W^5-1.
    c = [0]*5
    for i,x in enumerate(digits(a)):
        for j,y in enumerate(digits(b)):
            c[(i+j)%5] += x*y
    return to_int(t-c[4] for t in c[:4])


def run():
    p,q = 3,5
    B = list(lifts(p,q))
    assert len(B) == mass(p,q) == 400
    occurred = Counter(t for b in B for t in b)
    assert set(occurred.values()) == {3}
    A = list(product(range(q),repeat=p))
    D = sorted({vec(a,u,q) for b in B for u,v in b for a in range(q)})
    m = len(D)
    assert m == 81
    idx = {t:i for i,t in enumerate(D)}
    plans = {}
    for s in A:
        row = Counter()
        for b in B:
            labels = [vec(dot(v,s,q),u,q) for u,v in b]
            assert tuple(sum(z)%q for z in zip(*labels))==s
            row[tuple(sorted(idx[t] for t in labels))] += 1
        # In addition to checking the projections, check all label collapses.
        assert sum(row.values())%3==1
        cnt = Counter()
        for mon,c in row.items():
            for i in mon:
                cnt[i] += c
        assert all(x%3==0 for x in cnt.values())
        plans[s] = {mon:c%3 for mon,c in row.items() if c%3}
    print('S',len(A),'D',m,'projectors',len(occurred),'formal expansions',len(A)*len(B))
    U = range(81)
    times = [[fm(a,b) for b in U] for a in U]
    plus = [[to_int(x+y for x,y in zip(digits(a),digits(b))) for b in U] for a in U]
    frob = [times[times[a][a]][a] for a in U]
    omega = [1]
    for _ in range(4):
        omega.append(times[3][omega[-1]])
    assert times[3][omega[-1]]==1 and len(set(omega))==5
    orbits = []
    seen = {0}
    for i,t in enumerate(D):
        if i not in seen:
            orbit = [idx[vec(3**j,t,q)] for j in range(4)]
            seen.update(orbit)
            orbits.append(orbit)
    assert len(orbits)==20
    def lift(y):
        Y = [y[0]]+[0]*(m-1)
        for j,orb in enumerate(orbits):
            z = to_int(y[4*j+1:4*j+5])
            for i in orb:
                Y[i] = z
                z = frob[z]
        return Y
    def chars(x):
        values = [omega[dot(t,x,q)] for t in D]
        y = [1]+[z for orb in orbits for z in digits(values[orb[0]])]
        assert values == lift(y)
        return y
    W = [lift([int(i==j) for i in range(m)]) for j in range(m)]
    def sumf(items):
        z = 0
        for a in items:
            z = plus[z][a]
        return z
    def compile_plane(db):
        co = {}
        for s in A:
            h = times[2][sumf(times[a][omega[-dot(s,x,q)%q]] for x,a in zip(A,db))]
            for mon,c in plans[s].items():
                co[mon] = plus[co.get(mon,0)][times[h][c]]
        return [(i,j,k,c) for (i,j,k),c in sorted(co.items()) if c]
    def serve(y,poly,raw):
        Y = lift(y)
        z = 0
        grad = [0]*m
        for i,j,k,c in poly:
            a,b,d = Y[i],Y[j],Y[k]
            z = plus[z][times[times[a][b]][times[c][d]]]
            if raw:
                grad[i] = plus[grad[i]][times[times[b][d]][c]]
                grad[j] = plus[grad[j]][times[times[a][d]][c]]
                grad[k] = plus[grad[k]][times[times[a][b]][c]]
        assert z < 3
        if not raw:
            return z
        out = [sumf(times[g][v] for g,v in zip(grad,w)) for w in W]
        assert max(out)<3
        out[0] = (out[0]+z)%3
        return out
    rng = Random(7329)
    db = [rng.randrange(9) for _ in A]
    polys = [compile_plane([a//w %3 for a in db]) for w in [1,3]]
    print('nonzero terms per prime coordinate',*[len(poly) for poly in polys])
    for seed in range(3):
        y = [rng.randrange(3) for _ in range(m)]
        raw = [serve(y,poly,True) for poly in polys]
        for x,target in zip(A,db):
            d = chars(x)
            r = addvec(y,d,3)
            sh = [serve(r,poly,False) for poly in polys]
            value = [dot(d,line,3) for line in raw]
            assert sum(3**j*((a-b)%3) for j,(a,b) in enumerate(zip(sh,value)))==target
        print('seed',seed,'last X',x,'scalar',sh,'dot',value,'record',target)
    print('query trits',''.join(map(str,y)),''.join(map(str,r)))
    print('original F9 words',''.join(str(a+3*b) for a,b in zip(*raw)))
    bits = [(3**t-1).bit_length() for t in (m,m,2*m,2)]
    words = 2*((m+1)//2)+m+1
    print('trit uploads each',m,'F9 downloads',m,1,'raw bits',bits,sum(bits),
          'padded',words,'words of 4 bits',words*4)


if __name__ == '__main__':
    for p,q in [(3,5),(5,7),(7,17),(11,19)]:
        complete(p,q)
    run()
