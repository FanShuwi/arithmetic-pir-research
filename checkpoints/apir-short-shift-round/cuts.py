"""Finite exact checks for the tensor subspace criterion in CUTS.md."""
from itertools import product, combinations
from fractions import Fraction as F
from collections import Counter


def bits(x,n):
    return [i for i in range(n) if (x>>i)&1]


def dot(x,y):
    return (x&y).bit_count()&1


def independent(coefficients):
    piv = {}
    for a in coefficients:
        while a:
            k = a.bit_length()
            if k in piv:
                a ^= piv[k]
            else:
                piv[k] = a
                break
        else:
            return False
    return True


def invert_action(M,u):
    # The output is the two-bit vector u^T M.
    return (M&3 if u&1 else 0) ^ (M>>2 if u&2 else 0)


def outer(u,v):
    return (v if u&1 else 0) ^ (v<<2 if u&2 else 0)


def transpose(A):
    return (A&9) ^ ((A&2)<<1) ^ ((A&4)>>1)


lines = (1,2,3)
duals = {v:next(u for u in lines if not dot(u,v)) for v in lines}
groups = tuple((u,v) for u in lines for v in lines if v!=u)
subspaces = (0,1,2,3,4)  # 4 denotes the full binary plane.


def sample_network():
    invertibles = [A for A in range(16) if all(invert_action(A,u) for u in lines)]
    basis = next(z for z in combinations(invertibles,4) if independent(z))
    print('independent nonsingular targets',basis)
    for partial in (False,True):
        tv = [F(0),F(0)]
        err = F(0)
        cnt = 0
        costs = Counter()
        for X in range(16):
            allviews = []
            for M in basis:
                views = [Counter(),Counter()]
                bad = 0
                for u,pad,guess in product(lines,range(4),range(2)):
                    # L sees u and answers the entire row.
                    row = invert_action(X,u)
                    # Remove the column span of u. v is uniform since M is invertible.
                    v = invert_action(M,duals[u])
                    a,b = next((a,b) for a,b in product(range(4),repeat=2)
                               if outer(u,a)^outer(b,v)==M)
                    assert v and b
                    # Only in the second test: adaptively request a one-bit
                    # right answer after certain first replies.
                    short = bool(partial and (row&1) and pad==0)
                    col = invert_action(transpose(X),v)
                    reply = col&1 if short else col
                    col_seen = (reply | (guess<<1)) if short else reply
                    decoded = dot(a,row)^dot(b,col_seen)
                    bad += decoded != dot(X,M)
                    views[0][u,row] += 1
                    views[1][v,short,reply] += 1
                    # Send a flag only in the partial protocol.
                    costs[2+2+int(partial)+2+(1 if short else 2)] += 1
                    cnt += 1
                allviews.append(views)
                err = max(err,F(bad,24))
            for left,right in product(allviews,repeat=2):
                for i in range(2):
                    tv[i] = max(tv[i],F(sum((left[i]-right[i]).values()),24))
        print('partial',partial,'count',cnt,'bits',sorted(costs.items()),
              'max error',str(err),'TV',*[str(t) for t in tv])
        assert err*2 + sum(tv) < 1
        if not partial:
            assert err == sum(tv) == 0
        else:
            assert tv[0]==0 and tv[1]>0 and err>0


# Eight inequalities on a six-coordinate real weight vector.
triples = tuple(product(range(2),repeat=3))
rows = [tuple(F(bit==t[i]) for i in range(3) for bit in range(2)) for t in triples]


def inner(a,b):
    return sum(x*y for x,y in zip(a,b))


def kkt(S):
    # Candidate minimum for the active subset S, using rational arithmetic.
    m = len(S)
    A = [[inner(rows[i],rows[j]) for j in S]+[F(1)] for i in S]
    for j in range(m):
        k = next((k for k in range(j,m) if A[k][j]),None)
        if k is None:
            return None
        A[j],A[k] = A[k],A[j]
        A[j] = [x/A[j][j] for x in A[j]]
        for k in range(m):
            if k != j:
                A[k] = [x-A[k][j]*y for x,y in zip(A[k],A[j])]
    if min(row[-1] for row in A)<0:
        return None
    return tuple(sum(row[-1]*rows[i][j] for i,row in zip(S,A)) for j in range(6))


def minimizing_weights():
    result = {}
    for t in range(1,256):
        w = kkt(bits(t,8))
        if w is None:
            continue
        norm = inner(w,w)
        assert min(w)>=0 and all(w[i]+w[i+1]==norm for i in (0,2,4))
        extra = [i for i in range(8) if not (t>>i&1) and inner(w,rows[i])>=1]
        for subset in range(1<<len(extra)):
            supp = t+sum(1<<extra[i] for i in bits(subset,len(extra)))
            assert result.get(supp,(norm,w)) == (norm,w)
            result[supp] = norm,w
    assert len(result)==255
    return result


def tensor(u,v,w):
    return sum((w if (u>>i&1) and (v>>j&1) else 0)<<(4*i+2*j)
               for i,j in product(range(2),repeat=2))


def dual_basis(g):
    return duals[g[1]],duals[g[0]]


def annihilator(u):
    if u==4:
        return ()
    if u:
        return (duals[u],)
    return (1,2)


def flag(w,B,U):
    if U==4:
        return w[0]+w[1]
    if U==0:
        return F(0)
    if U==B[0]:
        return w[0]
    if U==B[1]:
        return w[1]
    return min(w)


def all_tensors():
    W = minimizing_weights()
    frames = []
    for bases in product(groups,repeat=3):
        tests = [tensor(*f) for f in product(*(dual_basis(B) for B in bases))]
        frames.append((bases,tests))
    # Direct containment by all annihilating products. No use of weights.
    tests = {U:[tensor(*f) for f in product(*(annihilator(u) for u in U))]
             for U in product(subspaces,repeat=3)}
    counts = Counter()
    covered = 0
    for x in range(1,256):
        choices = []
        for B,words in frames:
            coords = sum(dot(x,t)<<i for i,t in enumerate(words))
            choices.append((*W[coords],B))
        norm,w,B = min(choices)
        counts[norm] += 1
        for U,forms in tests.items():
            z = sum(flag(w[2*i:2*i+2],B[i],U[i]) for i in range(3))/norm
            if not any(dot(t,x) for t in forms):
                covered += 1
                assert z >= 1
            assert 0<=z<=3
    print('tensor norm histogram',[(str(k),n) for k,n in sorted(counts.items())])
    print('tensor tests',255*len(tests),'covers',covered,'frames per tensor',len(frames))


if __name__ == '__main__':
    sample_network()
    all_tensors()
