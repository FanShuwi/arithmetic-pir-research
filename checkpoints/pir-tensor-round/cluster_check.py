"""Local exact identities and graph averaging. The path is not a PIR itself."""
from fractions import Fraction
from itertools import permutations, combinations
from binary_check import bitpar, biases, make_graph, val


def basis(words):
    b = {}
    for word in words:
        while word:
            k = word.bit_length()
            if k not in b:
                b[k] = word
                break
            word ^= b[k]
    return list(b.values())


def covers(rows, x):
    return len(basis(rows + [x])) == len(basis(rows))


def tests(rows, lin=0):
    # Fit on a pivot complement. For this test all quadratic forms are sums
    # on disjoint blocks and the radical defect is supplied separately.
    return basis(list(rows) + [lin])


def path():
    k, m = 7, 2
    width, common = 1 + 3*m, 32
    n = width*k + common
    fixed = make_graph(n, [(i, i+1) for i in range(k*width, n, 2)])
    assert len(basis(fixed)) == common
    A, lin, defect, extra = [fixed], [0], [0], [[] for _ in range(k+1)]
    a, b, c = [(2**m-1) << (k*m) for k in range(3)]
    delta = make_graph(width, [(i, j) for i in range(3*m)
                              for j in range(i) if i//m != j//m])
    target = 1 << (width-1)
    assert len(basis(delta)) == 2
    assert all(val(delta, x) ^ bitpar(x & (a ^ target))
               ^ (bitpar(x & (a ^ b)) & bitpar(x & (a ^ c))) ==
               bitpar(x & target) for x in range(1<<width))
    assert min((a ^ z).bit_count() for z in (0, a ^ b, a ^ c, b ^ c)) == m
    assert abs(biases(delta)[a]) == (1 << (width-1))
    for e in range(k):
        shift = width*e
        block = [0]*n
        for i, r in enumerate(delta):
            block[shift+i] = r << shift
        A.append([x ^ y for x, y in zip(A[-1], block)])
        lin.append(lin[-1] ^ ((target ^ a) << shift))
        # On the radical, the nonlinear block is the parity of its first group.
        assert all(val(delta, x) == bitpar(x & a) for x in range(1<<width)
                   if not any(bitpar(x & row) for row in delta))
        defect.append(defect[-1] ^ (a << shift))
        extra[e+e%2].extend([(a^b) << shift, (a^c) << shift])
    for i in range(k+1):
        assert len(basis(A[i])) == common + 2*i
    for role in (0, 1):
        centers = list(range(role, k+1, 2))
        h = 4
        orders = list(permutations(centers))
        hits, checked = [0]*k, 0
        for rad in range(1, h+1):
            for order in orders:
                own = [next(c for c in order if abs(c-j)<=rad)
                       for j in range(k+1)]
                spaces = []
                for j, root in enumerate(own):
                    rows = [x ^ y for x, y in zip(A[j], A[root])]
                    assert len(basis(rows)) == 2*abs(root-j)
                    space = tests(rows, lin[j]^defect[j]^lin[root]^defect[root])
                    assert len(space) <= 2*rad+1
                    spaces.append(space + extra[j])
                for e in range(k):
                    if own[e] == own[e+1]:
                        assert covers(spaces[e]+spaces[e+1], target << (e*width))
                        hits[e] += 1
                        checked += 1
        for e in range(k):
            balls = [sum(min(abs(c-e),abs(c-e-1))<=j for c in centers)
                     for j in range(h+1)]
            mean = sum(Fraction(x,y) for x,y in zip(balls, balls[1:]))/h
            true = Fraction(hits[e], h*len(orders))
            assert true >= mean and mean**h >= Fraction(1,len(centers))
        print("path", k, "role", role, "common rank", common,
              "per-edge defect", m, "kept proofs", checked,
              "least survival", min(Fraction(z, h*len(orders)) for z in hits))
    # At each name the high-rank observation and affine observations generate
    # only two polar matrices. Rank radius zero needs exactly two centers.
    assert all(len(extra[j])<=4 for j in range(k+1))
    print("per name: two polar classes, up to four further linear tests")


def cluster_test():
    # Large, unrelated common quadratic plus three possible local residuals.
    n = 12
    B = make_graph(n, [(i, i+1) for i in range(0,12,2)])
    q = [(1,2), (4,6), (7,8)]
    parities = []
    for mask in range(8):
        residual = make_graph(n, [ij for k,ij in enumerate(q) if (mask>>k)&1])
        f = [u ^ v for u, v in zip(B, residual)]
        parities.append((f,residual))
        assert len(basis(residual)) <= 6
    shared = basis(sum((r for _,r in parities), []))
    assert len(shared)==6
    for f,r in parities:
        vals = {}
        for x in range(1<<n):
            y = tuple(bitpar(a & x) for a in shared)
            z = val(f,x) ^ val(B,x)
            assert z == vals.setdefault(y,z) == val(r,x)
    for r in range(1,4):
        for subset in combinations(q, r):
            assert len(basis(make_graph(n, subset))) == 2*r
    print("all 8 residuals determined from one six-row space on all 4096 inputs")


def alignment():
    # F4 = F2[w]/(w^2+w+1), 2=w, 3=w+1. Four disjoint
    # hyperbolic pairs make W of polar rank 8. One extra pair makes P's error.
    table = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
    def mul(x,y):
        return table[x][y]
    assert 8>(2*1+1)*2
    good=bad_unscaled=0
    for a in range(1,4):
        for b in range(1,4):
            lift = mul(a,2)^mul(b,3)
            polar_rank = 2 + 8*bool(lift)
            if polar_rank>2:
                continue
            assert lift==0
            good+=1
            for w in range(4):
                for error in range(4):
                    P,Q = mul(2,w)^error,mul(3,w)
                    raw = mul(a,P)^mul(b,Q)
                    proper = mul(a,P^mul(2,w))^mul(b,Q^mul(3,w))
                    assert raw==proper==mul(a,error)
                    bad_unscaled+=int(raw!=(mul(a,P^w)^mul(b,Q^w)))
    assert good==3 and bad_unscaled==36
    print("F4 projective alignment: good pairs",good,
          "unscaled cancellation errors",bad_unscaled,"of",16*good)


if __name__=="__main__":
    path()
    cluster_test()
    alignment()
