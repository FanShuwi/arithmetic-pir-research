"""Test whether fixing 1 alone suffices for equivariance in the original lowering algebra."""
from contextlib import redirect_stdout
from io import StringIO
from importlib.util import spec_from_file_location, module_from_spec
from itertools import product
from pathlib import Path

source = Path(__file__).resolve().parents[1] / 'symmetry' / 'cyclic.py'
spec = spec_from_file_location('cyclic_lowering', source)
cyclic = module_from_spec(spec)
spec.loader.exec_module(cyclic)

def main():
    compared = 0
    first_orbit = None
    first_counts = None
    # Only the 27 public linear projections fixing 1 vary. The input and local
    # polynomial are held fixed. This checks a hypothesis of the growth proof.
    for tail in product(range(3),repeat=3):
        coords = (1,) + tail
        def projection(x):
            return sum(a*b for a,b in zip(coords,cyclic.digits(x))) % 3
        cyclic.project = projection
        cyclic.coefficients.cache_clear()
        for seed in ((),(0,),(255,),(0,255)):
            for z,i in product((0,255),repeat=2):
                coeffs=cyclic.coefficients(cyclic.vector(seed,z))
                compared+=1
                mismatch=next((A for A in range(256)
                               if coeffs[cyclic.rotate(A)]!=coeffs[A]),None)
                hist=cyclic.hist(coeffs,i,z)
                base=(int(coeffs[0]==1),int(coeffs[0]==2))
                if mismatch is not None and first_orbit is None:
                    first_orbit=(coords,seed,i,z,mismatch,cyclic.rotate(mismatch),
                                 coeffs[mismatch],coeffs[cyclic.rotate(mismatch)])
                if tuple(x%2 for x in hist)!=base and first_counts is None:
                    first_counts=(coords,seed,i,z,hist,base)
                qnext=cyclic.coefficients(cyclic.vector(set(seed)^{i},z))
                r=cyclic.hist(qnext,i,z)
                assert ((r[0]-r[1])-(hist[0]-hist[1]))%3 == ((1-2*(i in seed))*(z==i))%3
        if first_counts and first_orbit:
            break
    print('real seed/target/column triples inspected',compared)
    print('projection, seed, i, z, A, rotate(A), coefficients:',first_orbit)
    print('projection, seed, i, z, integer hist, expected empty-bin residue:',first_counts)
    assert first_orbit is not None
    assert first_counts == ((1, 0, 0, 1), (0,), 255, 255, (114, 65), (0, 0))

if __name__=='__main__':
    main()
