"""Same physical 48-dimensional instance, supplemental native-prime certificates."""
from itertools import product
import numpy as np

import certificate as trial


def setup_face(a,b):
    assert a<=23 and b<=25
    trial.LEFT, trial.RIGHT = a,b
    trial.ORBIT = list(product(range(a+1),range(b+1)))
    trial.incidence.cache_clear()


def run():
    # Each role's full endpoint mask uses q=1+weight(left)+w*weight(right)
    # on 23+25 binary features. Fill any unused coordinates with zeros on this
    # database support. The original full-dimensional coefficient map, residues
    # and complete physical menus are unchanged. Rows involving an inactive
    # coordinate as a weight vanish; an ordinary monomial involving a frozen
    # coordinate has only a nonempty zero bin, equal to the unchanged weight.
    cases = [(2,23,25,1),(3,23,25,7),(5,23,25,0),(7,23,25,7),
             (11,21,21,0),(17,23,25,7),(19,18,18,0),(23,22,22,0)]
    for p,a,b,w in cases:
        setup_face(a,b)
        results = []
        for u in trial.UNITS:
            restricted = trial.all_rows((u,),w)
            rank,z = trial.echelon(restricted,p)
            assert z is not None and z[0] == 1
            trial.verify_physical_rows(z,p,(u,),w)
            results.append((u,rank,int(np.count_nonzero(z))))
        print(f'F_{p}, active coordinates {a}+{b}, ambient 23+25, w={w}: {results}')
    print('Each tuple = (unit, rank, nonzero orbit count). Every witness has target 1, every physical response entry is 0.')
    print('All eight possible selectors are covered at a fixed left endpoint for each native characteristic.')


if __name__ == '__main__':
    run()
