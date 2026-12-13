"""Finite certificates for HOLE.md. All coefficients are reduced modulo p."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations



def eliminate(columns, p, track=False):
    # Is (1,0,...) in the column span? Its coordinate has the lowest pivot.
    names = {}
    piv = {}
    def scale(row, c):
        return {k: v*c % p for k, v in row.items()}

    for key, values in columns:
        column = {-1: 1}
        for entry, value in values.items():
            if value % p:
                column[names.setdefault(entry, len(names))] = value % p
        combo = {key: 1} if track else {}
        while column:
            i = max(column)
            f = column[i]
            if i == -1:
                return scale(combo, pow(f, -1, p)) if track else True
            if i not in piv:
                inv = pow(f, -1, p)
                piv[i] = (scale(column, inv), scale(combo, inv))
                break
            for D, E in zip((column, combo), piv[i]):
                for k, v in E.items():
                    D[k] = (D.get(k, 0) - f*v) % p
                    if not D[k]:
                        del D[k]
    return False


def center(monomial):
    negated = tuple(-a for a in reversed(monomial))
    return min(monomial, negated)


def direct(p, low, M):
    # No shape restriction. Include all derivative orders 1 through p-2.
    # Symmetry under a -> -a preserves solvability, since 2 is invertible.
    A = [a for a in range(-M, M+1) if abs(a) >= low]
    def columns():
        for nu in combinations_with_replacement(A, p):
            if sum(nu) or nu != center(nu):
                continue
            counter = Counter(center(J) for k in range(1, p-1)
                              for J in combinations(nu, k))
            yield nu, counter
    return eliminate(columns(), p)


def shape(K):
    return tuple(i-K[0] for i in K)


def mirror(K):
    return tuple(K[-1]-x for x in reversed(K))


def orbit(K):
    K = shape(K)
    return min(K, mirror(K))


def shapes(p, low, M, track):
    def columns():
        for a in combinations(range(1, M-(low-1)*(p-1)+1), p-1):
            K = (0,) + tuple(x+(low-1)*(j+1) for j, x in enumerate(a))
            if K == orbit(K):
                yield K, Counter(orbit(J) for J in combinations(K, p-1))
    result = eliminate(columns(), p, track)
    if not result or not track:
        return result
    # Spread each orbit back out, including self-mirror cases.
    weights = Counter()
    for K, v in result.items():
        for J in (K, mirror(K)):
            weights[J] += v*pow(2, -1, p)
    weights = {K: v % p for K, v in weights.items() if v % p}
    assert sum(weights.values()) % p == 1
    for k in range(1, p):
        test = Counter()
        for K, v in weights.items():
            assert K[0] == 0 and K[-1] <= M
            assert all(b-a >= low for a, b in zip(K, K[1:]))
            for J in combinations(K, k):
                test[shape(J)] += v
        assert all(x % p == 0 for x in test.values())
    return weights


def expand(p, weights):
    terms = Counter({(0,)*p: 1})
    for perm in permutations(range(p)):
        sign = (-1)**sum(perm[i] > perm[j] for i, j in combinations(range(p), 2))
        for K, v in weights.items():
            exps = tuple(sorted(K[j]-K[perm[j]] for j in range(p)))
            terms[exps] -= sign*v
    P = {nu: v % p for nu, v in terms.items() if v % p}
    assert all(sum(nu) == 0 and 0 not in nu for nu in P)
    assert sum(P.values()) % p == 1
    for k in range(1, p-1):
        test = Counter()
        for nu, v in P.items():
            for beta in combinations(nu, k):
                test[beta] += v
        assert all(x % p == 0 for x in test.values())
    return len(P)


def main():
    for p, lows in [(3, [1, 2, 3, 6]), (5, [1, 2, 3, 4, 5]), (7, [1])]:
        for low in lows:
            M = (2*p-3)*low + int(low % p != 0)
            assert not shapes(p, low, M-1, False)
            weights = shapes(p, low, M, True)
            assert weights
            count = expand(p, weights) if p <= 5 else "skip"
            jets = "skip"
            if p == 3 or (p == 5 and low == 1):
                assert not direct(p, low, M-1)
                assert direct(p, low, M)
                jets = "fail/pass"
            print("p,l,M,shapes,terms,all-form test:", p, low, M, len(weights),
                  count, jets)
            if (p, low) == (3, 3):
                print("translated shapes and weights", sorted(weights.items()))


if __name__ == "__main__":
    main()
