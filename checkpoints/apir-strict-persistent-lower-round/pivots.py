"""Check the bilinear pivot proof, including a family attaining pH."""
from itertools import product
from random import Random
from guards import rank


def det(x, y, p):
    return (x[0]*y[1]-x[1]*y[0]) % p


def tight(a, b, p):
    r = Random(12011+p)
    d = a*(b+1)
    n = 3*a*b
    assert 2*a*b+d-n == a
    all_M, all_K, rows = [], [], []
    cases = 0
    for j in range(b):
        for h in range(a):
            for _ in range(9):
                u, v = [[r.randrange(p) for l in range(b)] for i in (0,1)]
                U = [(u[l]+(l!=j))%p for l in range(b)]
                V = [(v[l]+(l==j))%p for l in range(b)]
                x, y, z = [[r.randrange(p) for i in range(a*b)] for t in range(3)]
                def answer(m, t):
                    return [(z[k]+(x[k]+m[k%b])*(y[k]+t[k%b])) % p for k in range(a*b)]
                A = answer(u, v)
                C = answer(U, V)
                B = sum(y[h*b:(h+1)*b]) % p
                w = h*b+j
                rx = (C[w]-A[w]-u[j]) % p
                ry = (B-sum(C[h*b+l]-A[h*b+l]-v[l] for l in range(b) if l!=j)) % p
                rz = (A[w]-(rx+u[j])*(ry+v[j])) % p
                assert (rx, ry, rz) == (x[w],y[w],z[w])
                # Reverse pass on the actual decoder for Z[h,j].
                def gradient(x, y):
                    result = []
                    for k in range(a*b):
                        c = (-(y[w]+v[j]) if k==w else x[w]+u[j]) if k//b==h else 0
                        l = k%b
                        left, right = int(k==w)-c, c
                        assert left+right == int(k==w)
                        wx = (left*(y[k]+v[l])+right*(y[k]+V[l]))%p
                        wy = (left*(x[k]+u[l])+right*(x[k]+U[l]))%p
                        assert wx==0 and wy == ((x[w]+u[j]) if k//b==h else 0)%p
                        result.append((wx,wy))
                    return result
                gradient(x,y)
                if p > 2:
                    inv = pow(2,-1,p)
                    X = [-(u[k%b]+U[k%b])*inv%p for k in range(a*b)]
                    Y = [-(v[k%b]+V[k%b])*inv%p for k in range(a*b)]
                    M = [((Y[k]+v[k%b])%p,(X[k]+u[k%b])%p) for k in range(a*b)]
                    all_M.append(sum(M,()))
                    base = gradient(X,Y)
                    X[w] += 1
                    # w is affine here, so a unit difference equals its derivative.
                    nxt = gradient(X,Y)
                    diff = [tuple((c-d)%p for c,d in zip(n,t)) for n,t in zip(nxt,base)]
                    all_K.append(sum(diff,()))
                    pivots = [det(m,u,p) for m,u in zip(M,diff)]
                    assert [i for i,z in enumerate(pivots) if z] == [w]
                    rows.append(pivots)
                cases += 1
    if p>2:
        assert rank(all_M,p)==b and rank(all_K,p)==a and rank(rows,p)==a*b
    return cases


def propagation():
    # Every earlier gate gets both a product and a gradient perturbation.
    # Raw rows at a fresh pair are new variables, hence both means can be zeroed.
    rng = Random(151)
    p = 11
    inv = pow(2,-1,p)
    total = zeroes = 0
    for g in (3,6,10):
        for batch in range(20):
            D = [[rng.randrange(p) if j<k//2 else 0 for j in range(g)] for k in range(2*g)]
            Q = [[rng.randrange(p) for _ in range(3)] for k in range(2*g)]
            q = [[rng.randrange(p) for _ in range(3)] for s in (0,1)]
            if batch%4==0:
                q[0]=q[1]
            def dot(u,v): return sum(a*b for a,b in zip(u,v))%p
            X = []
            P = [[],[]]
            for j in range(g):
                vals = [[],[]]
                for k in (2*j,2*j+1):
                    z = [dot(Q[k],q[s])+dot(D[k],P[s]) for s in (0,1)]
                    X.append((-sum(z)*inv)%p)
                    for s in (0,1):
                        vals[s].append((z[s]+X[k])%p)
                for s in (0,1): P[s].append((vals[s][0]*vals[s][1])%p)
                assert P[0]==P[1]
            # Output X and Z+sum c_j P_j. Recover Z by recomputing and
            # subtracting the left sum. All c_j chosen nonzero.
            co = [rng.randrange(1,p) for _ in range(g)]
            def run(s,k0):
                A, dA, P, dP = [], [], [], []
                for j in range(g):
                    for k in (2*j,2*j+1):
                        A.append((X[k]+dot(Q[k],q[s])+dot(D[k],P))%p)
                        dA.append((int(k==k0)+dot(D[k],dP))%p)
                    P.append(A[-1]*A[-2]%p)
                    dP.append((A[-1]*dA[-2]+A[-2]*dA[-1])%p)
                beta, dbeta = co.copy(), [0]*g
                z, dz = [0]*(2*g), [0]*(2*g)
                for j in reversed(range(g)):
                    for k in (2*j,2*j+1):
                        z[k] = (A[k^1]*beta[j])%p
                        dz[k] = (A[k^1]*dbeta[j]+dA[k^1]*beta[j])%p
                        for l in range(j):
                            beta[l] = (beta[l]+D[k][l]*z[k])%p
                            dbeta[l] = (dbeta[l]+D[k][l]*dz[k])%p
                return A, beta, dz
            for j in range(g):
                A, y, _ = run(0,2*j)
                Ar, _, _ = run(1,2*j)
                assert all((u+v)%p==0 for u,v in zip(A,Ar))
                M = [(A[2*k+1],A[2*k]) for k in range(g)]
                assert all((A[k]-inv*(dot(Q[k],q[0])-dot(Q[k],q[1])))%p==0 for k in range(2*g))
                if not y[j]: continue
                ds = [run(0,k)[2] for k in (2*j,2*j+1)]
                if any(M[j]):
                    vals = [[det(M[l],d[2*l:2*l+2],p) for l in range(g)] for d in ds]
                    assert all(not any(row[:j]) for row in vals)
                    assert any(row[j] for row in vals)
                    total += 1
                else:
                    vals = [det(ds[0][2*l:2*l+2],ds[1][2*l:2*l+2],p) for l in range(g)]
                    assert not any(vals[:j]) and vals[j]
                    zeroes += 1
    print("reverse directional pivots, nonzero and zero blocks",total,zeroes)


if __name__ == "__main__":
    for p in (2,3,5,7):
        print("field, recovery tests",p,sum(tight(a,b,p) for a,b in product((1,2,4),(1,3,5))))
    print("pH attained in each odd-characteristic example")
    propagation()
