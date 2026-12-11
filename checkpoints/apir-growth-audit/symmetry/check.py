"""Verify the calibration and the odd three-phase slice on the archived lowering."""
from collections import Counter
from itertools import product
from pathlib import Path
import sys

def native_path():
    here = Path(__file__).resolve()
    for base in here.parents:
        direct = base / 'apir-char3-round' / 'independent'
        if (direct / 'row_check.py').is_file():
            return direct
    raise RuntimeError('Expected archived sibling apir-char3-round/independent')
sys.path.insert(0,str(native_path()))
from row_check import compile_rows

def main():
    h = compile_rows()
    n = 4
    for y, vals in h.items():
        neg = tuple((-x)%3 for x in y)
        assert all((a+b)%3 == 0 for a,b in zip(vals,h[neg]))
    for c in range(3):
        assert h[(c,)*5] == [c]+[0]*15

    target = 3
    delta = [(1,)+tuple((u>>j&1)==(k%2) for j in range(4) for k in (0,1))
             for u in range(16)]
    phases = {}
    for b in range(1<<16):
        # Need an insertion from each of the three residue phases.
        if b>>target&1:
            continue
        q = tuple(sum((b>>u&1)*delta[u][c] for u in range(16)) for c in range(9))
        for t in range(3):
            if t not in phases and all((x-t*v)%3==0 for x,v in zip(q,delta[target])):
                phases[t]=(b,q)
        if len(phases)==3:
            break
    assert len(phases)==3
    def hist(q,z):
        lu=(q[0],)+tuple(q[1+2*j+(z>>j&1)] for j in range(4))
        vals=h[tuple(x%3 for x in lu)]
        match=15^(z^target)
        terms=[x for a,x in enumerate(vals) if a&match==a]
        return (terms.count(1),terms.count(2))
    signatures=[]
    for t in range(3):
        b,q=phases[t]
        qnext=tuple(x+y for x,y in zip(q,delta[target]))
        real=tuple(sum((((b^(1<<target))>>z)&1)*delta[z][c] for z in range(16)) for c in range(9))
        assert qnext==real
        hp=[hist(q,z) for z in range(16)]
        hn=[hist(qnext,z) for z in range(16)]
        assert hn==[hist(phases[(t+1)%3][1],z) for z in range(16)]
        signatures.append(hp)
        print('phase',t,'true insertion seed',b,'integer query',q,'target histogram',hp[target])
    for z in range(16):
        assert signatures[0][z]==(0,0)
        rp,sp=signatures[1][z]
        assert signatures[2][z]==(sp,rp)
        assert rp-sp==int(z==target)
    print('off-target phase 1 pairs:',sorted(Counter(p for z,p in enumerate(signatures[1]) if z!=target).items()))
    print('degree one signed readout r-s recovers on the three real insertions at this n; all 243 lookup vectors obey entry sign symmetry')
if __name__=='__main__':
    main()

def gap_two_six():
    from importlib.util import spec_from_file_location, module_from_spec
    from math import comb
    from sympy import Matrix
    from sympy.matrices.normalforms import hermite_normal_form
    source=(native_path().parent / 'codes' / 'check.py')
    spec=spec_from_file_location('archived_gap_checker',source)
    f=module_from_spec(spec)
    spec.loader.exec_module(f)
    _,deriv=f.small_polynomial()
    def alpha(mask):
        return f.pack([2-((mask>>(2*j))&1)-((mask>>(2*j+1))&1) for j in range(3)])
    def lowered(dummy, agree):
        a=alpha(dummy);g=alpha(agree);v=1
        # Upper lookup y_empty=1, y_singleton=bit of agree.
        for j,c in enumerate(deriv[1]):
            if c and j:
                m=f.M[f.P[a][26-j]][f.P[g][j]]
                v=f.A[v][f.M[m][c*pow(2,j,3)%3]]
        return v%3
    points=[]
    for agree in range(64):
        coefficients=[lowered(d, agree) for d in range(64)]
        for j in range(6):
            for d in range(64):
                if d>>j&1:
                    coefficients[d]=(coefficients[d]-coefficients[d^(1<<j)])%3
        selected=[x for d,x in enumerate(coefficients) if d&agree==d]
        p=selected.count(1),selected.count(2)
        assert (p[0]-p[1])%3==int(agree==63)
        points.append(p)
    assert points[63]==(1,0) and points[7]==(6,0) and points[13]==(1,4)
    # For target i=63, the agreement mask is the actual column index.
    print('Original six-bit single lowering; true seed b=0, target 63, left query all-zero.')
    for z in (63,7,13):
        print('  actual column',z,'common left bins (0,0), right bins',points[z])
    distinct=sorted(set(points))
    unit=Matrix([int(x==(1,0)) for x in distinct])
    for d in (4,5):
        m=Matrix([[comb(r,u)*comb(s,j-u) for j in range(d+1) for u in range(j+1)]
                   for r,s in distinct])
        works=hermite_normal_form(m)==hermite_normal_form(m.row_join(unit))
        print('  degree',d,'rational original/augmented ranks',m.rank(),m.row_join(unit).rank(),
              'integer unit membership',works)
        assert works==(d==5)

if __name__=='__main__':
    gap_two_six()
