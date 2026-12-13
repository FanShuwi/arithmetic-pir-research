"""Independent finite-space tests for LAYERS and ONE-MORE, over several primes."""
from itertools import product
from math import comb


def space(p, cols):
    piv = {}
    def reduced(col):
        v = dict(col)
        while v:
            h = max(v)
            if h not in piv:
                break
            c = v[h]
            for j,a in piv[h].items():
                b = (v.get(j,0)-c*a) % p
                if b:
                    v[j] = b
                else:
                    v.pop(j,None)
        return v
    for col in cols:
        v = reduced(col)
        if v:
            h = max(v)
            c = pow(v[h], -1,p)
            piv[h] = {j:(a*c)%p for j,a in v.items()}
    # Reduce all pivot positions, not just leading ones, for a linear quotient.
    def quotient(col):
        v = dict(col)
        out = {}
        while v:
            v = reduced(v)
            if v:
                h = max(v)
                out[h] = v.pop(h)
        return out
    return len(piv), quotient


def stretch(v,n):
    return {i*n+j:a for i,a in v.items() for j in range(n)}


def bits6():
    return [row for row in product(range(2),repeat=6)
            if sum(row) <= 2 or sum(row) >= 5]


def case(p,d,r,s,S):
    k = r+s+1
    grid = list(product(range(p),repeat=d))
    n,N = len(grid),len(S)
    assert len(set(S)) == N
    ix = {y:i for i,y in enumerate(grid)}
    def evaluate(multiple,exp):
        v = {}
        for j,a in enumerate(S):
            b = multiple
            for t,h in zip(a,exp):
                b *= t**h
            if b % p:
                v[j] = b%p
        return v
    vals = {t:evaluate(1,t) for t in grid}
    A = [vals[t] for t in grid if sum(t)<k]
    B = [vals[t] for t in grid if sum(t)<=k]
    ra,Q = space(p,A)
    rb = space(p,B)[0]
    assert ra == len(A)
    J,T = [],[]
    for t in grid:
        if sum(t)!=k+1:
            continue
        j = {}
        for h,x in enumerate(t):
            if x:
                f = list(t)
                f[h] -= 1
                for i,b in Q(evaluate(x,f)).items():
                    j[N*h+i] = b
        J.append(j)
        T.append({**j,**{N*d+i:b for i,b in vals[t].items()}})
    rj = space(p,J)[0]
    rboth = space(p,T+[{N*d+i:b for i,b in col.items()} for col in B])[0]
    formula = rboth-rj if (s+1)%p else rb

    # Direct solve with a completely unrestricted mask function on each side.
    # Each column comes from one coefficient at one actual site input.
    def columns():
        for role,cap in enumerate((r,s)):
            for u in grid:
                for t in grid:
                    if sum(t) <= cap:
                        yield {i*n+ix[tuple((x-role*z)%p for x,z in zip(u,S[i]))]:b
                               for i,b in vals[t].items()}
    def powercols():
        for role,cap in enumerate((r,s)):
            for t in grid:
                if sum(t)>cap:
                    continue
                for u in grid:
                    if sum(t)+sum(u)>k+1:
                        continue
                    col = {}
                    for i,c in vals[t].items():
                        for j,y in enumerate(grid):
                            b = c
                            for a,x,h in zip(S[i],y,u):
                                b *= (x+role*a)**h
                            if b%p:
                                col[i*n+j] = b%p
                    yield col
    def count(cols):
        candidates = []
        dim,Q0 = space(p,cols)
        for i in range(N):
            candidates.append(Q0(stretch({i:1},n)))
        return N-space(p,candidates)[0]
    direct = count(columns())
    limited = count(powercols())
    assert limited == formula and direct >= limited >= rb
    if len(J)==rj or len(B)-rb < (k+p-1)//(p-1):
        assert direct == rb
    print(p,d,r,s,N,len(B)-rb,len(J)-rj,rb,formula,limited,direct)


def identities(p):
    z = 0
    for w in range(2*p-1):
        o = max(0,w-p+1)
        M,m = w-o,w-2*o
        for l in range(m+1):
            for h in range(l+1):
                z += 1
                assert (comb(M-h,l-h)*comb(M,h)-comb(M,l)*comb(l,h)) % p == 0
    h = 0
    for W in range(1,10):
        for b in range(W+1):
            for v in range(W-b+1):
                # Inclusion matrix on all b,...,b+v and on b,...,b+v-1
                # at m=b+v or one extra free coordinate, kept small.
                if W-b-v>1 or W>6:
                    continue
                columns = [{j:1 for j in range(1<<W)
                            if b<=j.bit_count()<=b+v and i&j==i}
                           for i in range(1<<W) if i.bit_count()<=v]
                assert space(p,columns)[0] == len(columns)
                if b:
                    tr = [{j:1 for j in c if j.bit_count()<b+v} for c in columns]
                    assert space(p,tr)[0] == len(columns)-1
                    h += 1
    print('prime',p,'individual binomial checks',z,'consecutive windows',h)


if __name__ == '__main__':
    for p in (2,3,5,7,11):
        identities(p)
    print('p d r s N dim(Rk) dim(grad_kernel) rank(Pk) prediction limited direct')
    for p,d,r,s,limits in [
            (2,4,1,0,[1,2,3]),(2,4,1,1,[2,3,4]),(2,4,0,2,[2,3]),
            (2,5,2,1,[3,4]),(3,2,0,1,[1,2,3]),(3,2,1,1,[2,3,4]),
            (3,3,1,1,[2,3,4]),(5,2,1,1,[2,3]),
            (5,2,2,1,[3,4]),(5,2,0,3,[3,5])]:
        grid = list(product(range(p),repeat=d))
        for limit in limits:
            case(p,d,r,s,[x for x in grid if sum(x)<=limit or x==grid[-1]])
    case(2,6,2,0,bits6())
    case(2,6,1,1,bits6())
