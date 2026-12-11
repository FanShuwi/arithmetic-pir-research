"""Exact orbit-compressed certificates for the full weighted histogram readout."""
from functools import lru_cache
from math import comb, gcd
import numpy as np

LEFT, RIGHT = 23, 25
MOD = 30
UNITS = tuple(u for u in range(MOD) if gcd(u, MOD) == 1)
PERIODS = ((2, 4), (3, 3), (5, 5))
ORBIT = [(b, c) for b in range(LEFT + 1) for c in range(RIGHT + 1)]
SIEVE = [next(s for s in range(MOD) if all(s % p == int(h % period != 0)
                                               for p, period in PERIODS))
         for h in range(LEFT + RIGHT + 1)]


def binomial(n, j):
    return comb(n, j) if 0 <= j <= n else 0


@lru_cache(None)
def incidence(i, j):
    """Orbit multiplicities after fixing i and j prescribed distinct ones."""
    return np.array([binomial(LEFT-i, b-i)*binomial(RIGHT-j, c-j)
                     for b, c in ORBIT], dtype=np.int64)


def all_rows(units, right_weight):
    rows = [incidence(e, d-e) for d in range(6) for e in range(d+1)]
    phases = [np.array([(1+b+right_weight*c+u*SIEVE[b+c]) % MOD for b,c in ORBIT])
              for u in (0, *units)]
    for phase in phases:
        for h in range(MOD):
            choose = (phase == h)
            rows.extend(choose * incidence(e, f) for e,f in [(0,0),(1,0),(0,1)])
    return np.array(rows)


def echelon(rows, p):
    """Choose all other columns before column zero to find a target-one witness."""
    col = list(range(1, len(ORBIT))) + [0]
    a = np.unique(rows[:, col] % p, axis=0)
    pivots = []
    for j in range(a.shape[1]):
        k = len(pivots)
        candidates = np.flatnonzero(a[k:, j])
        if not len(candidates):
            continue
        i = candidates[0]+k
        a[[k, i]] = a[[i, k]]
        a[k, j:] = (a[k, j:] * pow(int(a[k,j]), -1, p)) % p
        hit = np.flatnonzero(a[k+1:,j]) + k+1
        a[hit, j:] = (a[hit, j:] - a[hit,j,None] * a[k,j:]) % p
        pivots.append(j)
    if a.shape[1]-1 in pivots:
        return len(pivots), None
    y = np.zeros(a.shape[1], dtype=np.int64)
    y[-1] = 1
    for i in reversed(range(len(pivots))):
        j = pivots[i]
        y[j] = -(a[i, j+1:] @ y[j+1:]) % p
    z = np.empty_like(y)
    z[col] = y
    assert z[0] == 1 and not np.any((rows%p @ z) % p)
    return len(pivots), z


def verify_physical_rows(x, p, units, right_weight):
    """Reconstruct EVERY physical row type directly, including the other bins."""
    def check(row):
        assert (row % p @ x) % p == 0
    for d in range(1, 5):
        for e in range(d + 1):
            f = d-e
            # coord z_T is Boolean: bucket 1 contains z_T and bucket 0 its complement.
            # Each variable is in T or outside T in the relevant group.
            for i,j in [(0,0),(1,0),(0,1)]:
                for ei in ([0,1] if i and e else [0]):
                    for fj in ([0,1] if j and f else [0]):
                        positive = incidence(e+i-ei, f+j-fj)
                        check(positive)
                        check(incidence(i,j) - positive)
                        # All remaining residue buckets are empty.
    for u in (0, *units):
        for residue in range(MOD):
            for i,j in [(0,0),(1,0),(0,1)]:
                row = incidence(i,j) * np.array([
                    (1+b+right_weight*c+u*SIEVE[b+c]) % MOD == residue for b,c in ORBIT])
                check(row)


def run():
    assert SIEVE[0] == 0 and all(SIEVE[1:])
    print(f'Blocks {LEFT}+{RIGHT}, N=2^{LEFT+RIGHT}, {len(ORBIT)} orbits, units {UNITS}',flush=True)
    for w in [0,7]:
        print(f'Unimodular first row mask q = 1+b+{w}c')
        rows = all_rows(UNITS,w)
        for p in [101,2,3,5]:
            rank, cert = echelon(rows, p)
            if cert is None:
                print(f'  F_{p} all units stacked: rank {rank}, target in orbit-restricted row space')
            else:
                verify_physical_rows(cert, p, UNITS, w)
                support = [(b,c,int(v)) for (b,c),v in zip(ORBIT,cert) if v]
                print(f'  F_{p} all units stacked: rank {rank}, adding target gives {rank+1}, target value {cert[0]}, nonzero orbits {len(support)}')
                print(f'  F_{p} certificate (b,c,value): {support}')
        for p in [101,2,3]:
            results = []
            for u in UNITS:
                rank,cert = echelon(all_rows((u,),w),p)
                if cert is not None:
                    verify_physical_rows(cert,p,(u,),w)
                results.append((u,rank,None if cert is None else int(np.count_nonzero(cert))))
            print(f'  F_{p} single units (unit, rank, normalized witness support or None): {results}',flush=True)


if __name__ == '__main__':
    run()
