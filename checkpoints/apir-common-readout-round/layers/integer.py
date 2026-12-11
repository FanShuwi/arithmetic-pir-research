"""Lift the sparse F_101 support to Z; verify every original row with Python integers."""
from math import gcd, lcm

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

import certificate as trial


def independent_rows_mod_prime(matrix, p):
    a = matrix.copy() % p
    order = list(range(a.shape[0]))
    rank = 0
    for j in range(a.shape[1]):
        candidates = np.flatnonzero(a[rank:, j])
        if not len(candidates):
            continue
        i = rank + int(candidates[0])
        order[rank], order[i] = order[i], order[rank]
        a[[rank, i]] = a[[i, rank]]
        a[rank, j:] *= pow(int(a[rank,j]), -1, p)
        a[rank, j:] %= p
        below = np.flatnonzero(a[rank+1:,j]) + rank+1
        a[below, j:] = (a[below,j:] - a[below,j,None]*a[rank,j:]) % p
        rank += 1
    return order[:rank]


def run():
    w = 7
    rows = trial.all_rows(trial.UNITS, w)
    _, mod_witness = trial.echelon(rows, 101)
    support = np.flatnonzero(mod_witness)
    weights = list(map(int, trial.incidence(0, 0)[support]))
    restricted = rows[:, support]
    # Divide out orbit sizes, then clear each row's denominators to keep coefficients small.
    reduced = []
    for row in restricted.tolist():
        multiple = lcm(*(wgt//gcd(n,wgt) for n,wgt in zip(row, weights)))
        reduced.append([n*multiple//wgt for n,wgt in zip(row, weights)])
    matrix = np.unique(np.array(reduced, dtype=np.int64), axis=0)
    independent = independent_rows_mod_prime(matrix, 101)
    selected = sp.Matrix(matrix[independent].tolist())
    basis = DomainMatrix.from_Matrix(selected).convert_to(sp.ZZ).nullspace().to_Matrix()
    assert basis.shape == (1,len(support))
    denominator = lcm(*weights)
    vector = [int(n)*(denominator//wgt) for n,wgt in zip(basis.tolist()[0], weights)]
    common = gcd(*vector)
    vector = [n//common for n in vector]
    if vector[0] < 0:
        vector = [-n for n in vector]
    # This final check uses the original, unscaled integer rows, including those not selected.
    for row in restricted.tolist():
        assert sum(a*b for a,b in zip(row, vector)) == 0
    assert trial.ORBIT[support[0]] == (0,0) and vector[0] != 0
    print('q=1+b+7c, all eight unit shifts stacked; ordinary degrees <=5 and all weighted histograms')
    print('Restricted orbit count:',len(support),'independent rows modulo 101:',len(independent))
    print('Primitive integer witness, target =',vector[0],'factors',sp.factorint(vector[0]))
    print('All original row sums = 0 in Z; largest entry has',max(abs(n).bit_length() for n in vector),'bits')
    print('Nonzero (b,c,value):',[(int(b),int(c),n) for j,n in zip(support,vector)
                                    for b,c in [trial.ORBIT[j]] if n])
    for p in sp.factorint(vector[0]):
        if p in (2,3,5):
            continue
        rank,x = trial.echelon(rows,p)
        if x is not None:
            trial.verify_physical_rows(x,p,trial.UNITS,w)
        print(f'F_{p} independent modular check: rank {rank}, target-one orbit witness support',
              int(np.count_nonzero(x)) if x is not None else None)


if __name__ == '__main__':
    run()
