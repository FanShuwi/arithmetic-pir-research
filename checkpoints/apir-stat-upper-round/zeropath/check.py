"""Exact rank, interpolation and selected flat gate checks. Python 3, NumPy."""
from itertools import combinations, product
from math import comb
from random import Random

import numpy as np


def profile(t, d, D):
    out = {t: [D+1]*(d+1)}
    start = 2*d+1
    for r in range(t, start, -1):
        L = out[r]
        out[r-1] = [(a+b+1)//2 for a, b in zip(L, L[1:] + [0])]
    assert all(v <= start-2*j+1 for j, v in enumerate(out[start]))
    for r in range(1, start):
        out[r] = [r-2*j+1 for j in range(r//2+1)]
    return out


def cube(t):
    return np.array([[b >> j & 1 for b in range(2**t)] for j in range(t)], dtype=np.int64)


def columns(X, z, L, p):
    powers = [np.ones_like(z)]
    for _ in range(1, L[0]):
        powers.append(powers[-1] * z % p)
    powers = np.array(powers)
    blocks = []
    for j, v in enumerate(L):
        masks = [A for A in combinations(range(len(X)), j)
                 if all(i+1 >= 2*k for k, i in enumerate(A, 1))]
        assert len(masks) == comb(len(X), j) - (comb(len(X), j-1) if j else 0)
        for A in masks:
            blocks.append(powers[:v] * np.prod(X[list(A)], axis=0, dtype=np.int64))
    return np.concatenate(blocks)


def solve(A, rhs, p):
    # Solve A x = rhs when A has full row rank. Work only on p < 100 here.
    assert p < 100 and A.shape[1] <= 1024
    A = A.copy() % p
    b = np.array(rhs, dtype=np.int64) % p
    pivots = []
    for i in range(len(A)):
        tail = np.flatnonzero(A[i])
        if not len(tail):
            return None
        j = int(tail[0])
        c = pow(int(A[i, j]), -1, p)
        A[i] = A[i]*c % p
        b[i] = b[i]*c % p
        v = A[i+1:, j].copy()
        A[i+1:] = (A[i+1:] - v[:, None]*A[i]) % p
        b[i+1:] = (b[i+1:] - v*b[i]) % p
        pivots.append(j)
    x = np.zeros(A.shape[1], dtype=np.int64)
    for i in reversed(range(len(A))):
        x[pivots[i]] = (b[i] - A[i] @ x) % p
    return x


def run(t, d, D, p, seed):
    assert D > 2*d and p > D
    rng = Random(seed)
    hist = profile(t, d, D)
    w = []
    for r in range(1, t+1):
        X = cube(r)
        S = 1 - 2*X
        full = [r - 2*j + 1 for j in range(r//2+1)]
        # Exercise both rank conditions at each size. No asymptotic search claim
        # for the base field alone. The proof permits an auxiliary extension.
        for candidate in rng.sample(range(1, p), p-1):
            z = (w+[candidate]) @ S % p
            M = columns(X, z, hist[r], p)
            f = np.zeros(len(M), dtype=np.int64)
            if r == t:
                f[D] = 1
            mu = solve(M, f, p)
            if mu is None:
                continue
            F = columns(X, z, full, p)
            assert F.shape == (2**r, 2**r)
            if solve(F, np.zeros(len(F), dtype=np.int64), p) is not None:
                break
        else:
            raise ArithmeticError((r, w))
        w.append(candidate)
    assert np.array_equal(M @ mu % p, f)
    power = np.ones_like(z)
    checks = 0
    for v in range(D+1):
        if v < D-d:
            for j in range(d+1):
                for A in combinations(range(t), j):
                    char = np.prod(S[list(A)], axis=0, dtype=np.int64)
                    assert int((char*power) @ mu) % p == 0
                    checks += 1
        if v == D:
            assert int(power @ mu) % p == 1
        power = power*z % p
    print(f"p={p} t={t} d={d} D={D} weights={w} ranks={len(M)}/{2**t}"
          f" (second/staircase), {checks} Walsh zeros, top=1")

    # For one hidden bit use the usual flat polynomial, homogenized to 2d+1.
    if D == 2*d+1:
        y = np.ones_like(z)
        parent = np.prod(S, axis=0, dtype=np.int64)
        # For a fixed offset b the ERROR vanishes on all near-top Walsh modes.
        # Top normalization uses the sum over the shifts, checked separately.
        pol = [0]*(D+1)
        for j in range(d+1, D+1):
            for k in range(D-j+1):
                pol[j+k] += comb(D,j)*comb(D-j,k)*(-1)**k
        verified = 0
        for x,b in product([0,1], range(p)):
            value = (x*z+b) % p
            P = np.zeros_like(z)
            for i,c in enumerate(pol):
                term = c*y
                for _ in range(i):
                    term = term*value % p
                for _ in range(D-i):
                    term = term*z % p
                P = (P+term) % p
            top = y.copy()
            for _ in range(D):
                top = top*z % p
            assert int(P @ mu) % p == x
            for j in range(d+1):
                for A in combinations(range(t), j):
                    char = np.prod(S[list(A)], axis=0, dtype=np.int64)
                    assert int((char*parent) @ (parent*mu*(P-x*top))) % p == 0
                    verified += 1
        print(f"p={p}: {verified} flat gate tests on both bits and every scalar offset")

        labels = np.arange(2**t)
        qp = labels[:, None] ^ labels[None, :]  # rows u, columns sigma
        zp = z[qp]
        checks = 0
        for x, pattern in product([0,1], range(3)):
            modulus = 256
            pad = np.array([((17*pattern*j + 111*j*j) % modulus)
                            for j in range(t)], dtype=np.int64)
            if pattern:
                pad[1] = modulus-1
            cut = next(j for j in range(modulus) if j not in pad and
                       j not in (pad+1) % modulus)
            raw = (pad[:,None] + S*x) % modulus
            lifted = raw + (raw < cut)*modulus
            assert np.array_equal(lifted, pad[:,None] + (pad[:,None]<cut)*modulus + S*x)
            yi = lifted.T @ (S * np.array(w)[:,None]) % p
            B = (pad + (pad < cut)*modulus) @ (S * np.array(w)[:,None]) % p
            assert np.array_equal(yi,(x*zp+B) % p)
            flat = np.zeros_like(zp)
            for i,c in enumerate(pol):
                term = np.full_like(zp, c)
                for _ in range(i):
                    term = term*yi % p
                for _ in range(D-i):
                    term = term*zp % p
                flat = (flat+term) % p
            pub = parent * ((mu[qp]*flat).sum(axis=1) % p)
            for j in range(d+1):
                for A in combinations(range(t), j):
                    char = np.prod(S[list(A)], axis=0, dtype=np.int64)
                    assert int((char*parent) @ pub) % p == (x*len(z) if j==0 else 0) % p
                    checks += 1
        print(f"p={p}: {checks} top and near-top coefficients after full signed shift summation")


if __name__ == "__main__":
    run(9, 1, 27, 29, 0)
    run(8, 2, 5, 29, 0)
