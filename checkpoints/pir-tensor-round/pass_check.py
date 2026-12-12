"""Tiny exact Boolean examples of the strengthened pass. No asymptotic extrapolation."""
from itertools import product
from collections import Counter
from jet_check import rank_system


def bits(z):
    while z:
        v = z & -z
        yield v.bit_length()-1
        z ^= v


def dot(a,b):
    return (a & b).bit_count() & 1


def tensors(fs,m):
    row = 1
    for j,f in enumerate(fs):
        row = sum(row << (m**j*k) for k in bits(f))
    return row


def solve_chart(r0,D):
    # h=2, impose all moments 1 and lambda_p. The length-r0 chart suffices
    # for these particular tiny instances. Additional positions are fixed to one.
    m = r0+1
    def lift(t,fs):
        a = tensors(fs,m)
        return sum(a << (m**D*k) for k in bits(t))
    basis = {}
    columns = []
    for v in range(1<<r0):
        t = 1+2*v
        for fs in product([1]+[(2<<j)+(v>>j&1) for j in range(r0)],repeat=D):
            J = tuple(i for i,f in enumerate(fs) if dot(t,f))
            if len(J)>2: continue
            row = lift(t,fs)
            x = 1<<len(columns)
            columns.append((v,fs,J))
            while row:
                j = row.bit_length()-1
                if j not in basis:
                    basis[j] = row,x
                    break
                a,b = basis[j]
                row ^= a
                x ^= b
    row = lift((1<<m)-1,(1,)*D)
    x = 0
    while row:
        j = row.bit_length()-1
        if j not in basis: return None
        a,b = basis[j]
        row ^= a
        x ^= b
    ans = [columns[i] for i in bits(x)]
    # Introduce non-coordinate marked forms, including a nondetecting
    # one, by a multilinear expansion (sum is unchanged).
    result = []
    for v,fs,J in ans:
        ell = 2+(v&1)
        for choice in range(1<<len(J)):
            F = list(fs)
            for j,i in enumerate(J):
                F[i] = ell^(choice>>j&1)
            result.append((v,tuple(F),J))
    row = lift((1<<m)-1,(1,)*D)
    for v,fs,J in result:
        row ^= lift(1+2*v,fs)
    assert row==0
    return result


# A Boolean polynomial is a set of squarefree bit masks. Variables
# 0 .. r-1 are lambda. Higher bits are independent Y entries.
def mul(P,Q):
    R = set()
    for a in P:
        for b in Q: R ^= {a|b}
    return R


def prod(Ps):
    R = {0}
    for P in Ps: R = mul(R,P)
    return R


def subst(P,subs):
    R = set()
    for a in P: R ^= prod(subs[j] for j in bits(a))
    return R


def check(r0,D,chart):
    # The first r0 coordinates are an affine prefix. Slack 4 gives
    # l=d'+2 fresh directions. Use a genuinely tilted chart below.
    r = r0+4
    full = (1<<r)-1
    tdim = r+D*(r+1)
    def X(i): return {1<<i}
    def Y(i,k=0): return X(r+i*(r+1)+k)
    def sig(i,f): return {next(iter(Y(i,k))) for k in bits(f)}
    # Express each last coordinate as the sum of a fresh direction
    # and the first form. This tests nontrivial affine extensions.
    def mu(p): return X(p)^X(0)^({0} if v&1 else set())
    def Z(i,p): return Y(i,p+1)^Y(i,1)^(Y(i) if v&1 else set())
    def indicator(p,v): return X(p)^({0} if not v else set())
    old = prod([X(i) for i in range(r)]+[Y(i) for i in range(D)])
    I = set()
    sols = {d:rank_system(d,1,d+2) for d in (1,2)}
    stats = Counter()
    for v,fs,J in chart:
        ep = [dot(1+2*v,f) for f in fs]
        assert all(ep[i]==0 for i in range(D) if i not in J)
        Bs = [sig(i,f) for i,f in enumerate(fs)]
        for choice in range(1<<len(J)):
            rem = [i for k,i in enumerate(J) if (choice>>k)&1]
            if not all(ep[i] for i in rem): continue
            d = len(rem)
            l = d+2
            stats[len(J),sum(ep),d] += 1
            # Theta fixes the prefix and all but l tail positions to
            # one. mu=1 at the target v (tail set to ones).
            head = prod([indicator(j,v>>j&1) for j in range(r0)]+
                        [X(j) for j in range(r0+l,r)]+
                        [Bs[i]^(Y(i) if ep[i] else set()) for i in range(D) if i not in rem])
            end = set()
            for code in (bits(sols[d]) if d else [0]):
                term = {0}
                for p in range(r0,r0+l):
                    code,a = divmod(code,d+1)
                    term = mul(term,(Z(rem[a-1],p)^mul(mu(p),Y(rem[a-1]))) if a else mu(p))
                end ^= term
            I ^= mul(head,end)
    G = old ^ I
    assert G and max((x&full).bit_count() for x in G)<=r-2
    assert max((x>>r).bit_count() for x in G)<=D+2
    # Check the whole difference as an ANF for arbitrary shift bits c_i
    # simultaneously (no sampling of Y, c or lambda).
    sh = [X(j) for j in range(r)]
    for i in range(D):
        c = X(tdim+i)
        sh += [Y(i)^c]+[Y(i,j+1)^mul(c,X(j)) for j in range(r)]
    assert subst(I,sh)==I
    assert subst(G,sh)^G == subst(old,sh)^old
    print(f'h=2 D={D} r={r} chart={len(chart)} marked/detecting/retained={sorted(stats.items())}')
    print(f'  G terms={len(G)}, degree={max((x&full).bit_count() for x in G)}, symbolic all {tdim+D} bits correct')
    # One extra check with repeated names and a common old subset outside A.
    # u_i={r} union {i}; the extensions u_i+{j},u_j+{i} agree.
    names = {}
    def name(u):
        return X(names.setdefault(u,r+1+len(names)))
    sub = [X(j) for j in range(r)]
    for i in range(D):
        u = (1<<r)|(1<<i)
        sub += [name(u)]+[name(u|(1<<j)) for j in range(r)]
    real_shift = [X(j) for j in range(r+1)]+[X(idx)^{namecode} for namecode,idx in names.items()]
    rec = subst(G,sub)
    a = subst(old,sub)
    assert subst(rec,real_shift)^rec == subst(a,real_shift)^a
    print(f'  repeated overlapping names={len(names)}, real shift verified symbolically')


if __name__=='__main__':
    for D in [3,4]:
        for r in range(2,5):
            chart=solve_chart(r,D)
            if chart:
                check(r,D,chart)
                break
        else: raise AssertionError('no chart')
