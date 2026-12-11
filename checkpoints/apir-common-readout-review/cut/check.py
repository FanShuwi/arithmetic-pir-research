"""Independent audit of the published cut matrix; use its generator only.

Usage: python3 -B cut_independent.py PATH/TO/checkpoints/apir-common-readout-round/nonlin
"""
from collections import Counter
from itertools import combinations
from pathlib import Path
import importlib.util
import sys

from sympy import Matrix, eye, zeros, ZZ
from sympy.matrices.normalforms import smith_normal_decomp


def verify(generator, s):
    edges = [sum(1 << i for i in item) for item in combinations(range(s), 2)]
    N = len(edges)
    cuts = [tuple(j for j, edge in enumerate(edges) if (edge & T).bit_count() == 1)
            for T in edges]
    t = 2*(s-2)
    C = Matrix(generator(N, cuts)[0])
    assert C.shape == (2*t+(N-1).bit_length(), N)
    assert all(len(cut) == t for cut in cuts)
    assert all(sum(j in cut for cut in cuts) == t for j in range(N))
    assert all(any(j in cut and k in cut for cut in cuts) for j,k in combinations(range(N),2))
    inverses = {}
    for cut in set(cuts):
        A = C[:,list(cut)]
        snf, U, V = smith_normal_decomp(A, domain=ZZ)
        assert snf == U*A*V
        assert snf == eye(t).col_join(zeros(A.rows-t,t))
        L = V*U[:t,:]
        assert L*A == eye(t)
        inverses[cut] = L*C
    n_identities = 0
    for T,cut in zip(edges,cuts):
        full_counts = Counter()
        coefficients = inverses[cut]
        for q in range(1<<s):
            w = q ^ T
            full_counts[w] += 1
            difference = [((w&e).bit_count()%2)-((q&e).bit_count()%2) for e in edges]
            assert tuple(j for j,v in enumerate(difference) if v)==cut
            for row,j in enumerate(cut):
                # Compare all columns, including those outside the decoded cut.
                signed = difference[j]
                assert all(signed*difference[k]*coefficients[row,k] == (k==j)
                           for k in range(N))
                n_identities += N
        assert len(full_counts) == (1<<s) and set(full_counts.values()) == {1}
    print(f"K{s}: {len(set(cuts))} distinct supports / {N} names, Smith factors all one,"
          f" {N*(1<<s)*t} actual target/name/seed triples across every legal matching,"
          f" {n_identities} integer column coefficients, both full marginals uniform")


if __name__ == '__main__':
    spec = importlib.util.spec_from_file_location("archived_generator", Path(sys.argv[1])/"check.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    verify(mod.universal_rows, 4)
    verify(mod.universal_rows, 5)
