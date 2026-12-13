"""Enumerate all relevant linear splittings and small Boolean identities."""
from collections import Counter
from itertools import combinations


def xor_span(basis):
    ans = [0]
    for x in basis:
        ans += [v ^ x for v in ans]
    return ans


def rank(a, n):
    piv = [0] * n
    for i in range(n):
        row = (a >> (i * n)) & ((1 << n) - 1)
        while row:
            p = row.bit_length() - 1
            if not piv[p]:
                piv[p] = row
                break
            row ^= piv[p]
    return sum(x != 0 for x in piv)


def transpose(a, n):
    return sum(((a >> (i*n+j)) & 1) << (j*n+i)
               for i in range(n) for j in range(n))


def orient(n):
    basis = [1 << (n*i+j) for i, j in combinations(range(n), 2)]
    size = 1 << (n*n)
    ranks = bytearray(rank(i, n) for i in range(size))
    tr = [transpose(i, n) for i in range(size)]
    symmetric = [i for i, j in enumerate(tr) if i == j]
    inputs = [i ^ tr[i] for i in xor_span(basis)]
    assert len(set(inputs)) == len(inputs)
    keep = [ranks[x] == 2 for x in inputs]
    print('dimension', n, 'symmetric additions', len(symmetric),
          'rank-two inputs', sum(keep))

    def test(bound):
        choices = [[x ^ a for a in symmetric if ranks[x ^ a] <= bound]
                   for x in basis]
        seen = [0] * (len(basis) + 1)

        def search(i, images):
            seen[i] += 1
            if i == len(basis):
                return images
            # Enforce all rank-two inputs in this newly determined coset.
            length = len(images)
            check = [x for j, x in enumerate(images) if keep[length+j]]
            for a in choices[i]:
                for x in check:
                    if ranks[x ^ a] > bound:
                        break
                else:
                    out = search(i+1, images + [x ^ a for x in images])
                    if out:
                        return out
            return None

        solution = search(0, [0])
        print(' bound', bound, 'admissible prefixes visited', seen)
        return solution

    assert not test(n-2)
    images = test(n-1)
    assert images and [i ^ tr[i] for i in images] == inputs
    counts = Counter(ranks[a] for a, ok in zip(images, keep) if ok)
    assert max(counts) == n-1
    # Every binary rank-two alternating matrix has six ordered bases.
    assert 4*6*sum(k*v for k, v in counts.items()) >= (n-1)*(1 << (2*n))
    print(' optimum', n-1, 'witness ranks', sorted(counts.items()))


def dot(a, b):
    return (a & b).bit_count() & 1


def outer(a, b, n):
    return sum(b << (n*i) for i in range(n) if a & (1 << i))


def check_normal(n):
    # Every ordered pair of binary vectors, including degenerate pairs.
    vals = range(1 << n)
    upper = sum(1 << (n*i+j) for i, j in combinations(range(n), 2))
    bias_cases = exact = mixed = 0
    for p in vals:
        for q in vals:
            wedge = outer(p, q, n) ^ outer(q, p, n)
            rows = [(wedge >> (n*j)) & ((1 << n)-1) for j in range(n)]
            span = set(xor_span(rows))
            r = rank(wedge, n)
            assert len(span) == 1 << r
            quad = [dot(wedge & upper, outer(x, x, n)) for x in vals]
            for x in vals:
                assert quad[x] ^ dot(p & q, x) == dot(p, x)*dot(q, x)
            for ell in vals:
                # Here ell already includes the target e_i.
                num = sum((-1)**(v ^ dot(ell, x))
                          for x, v in enumerate(quad))
                # Rank zero uses the empty symplectic decomposition.
                hit = (ell ^ ((p & q) if r else 0)) in span
                assert num*num == (1 << (2*n-r) if hit else 0), (p,q,ell,num,span,r)
                bias_cases += 1
                if hit:
                    if ell not in span:
                        mixed += 1
                    extra = ell ^ ((p & q) if r else 0)
                    for x in vals:
                        recovered = quad[x] ^ (dot(p, x)*dot(q, x) if r else 0)
                        assert recovered ^ dot(extra, x) == dot(ell, x)
                        exact += 1
    print('bias identities', bias_cases, 'biased outside polar image', mixed,
          'exact decodes', exact)
    assert mixed


if __name__ == '__main__':
    check_normal(5)
    for dim in (2, 3, 4):
        orient(dim)
