from pathlib import Path
import sys
from itertools import product
from collections import Counter
from fractions import Fraction
from math import ceil,log2
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'apir-char3-round/independent'))
from row_check import lowered

def walsh(values):
    a=values[:]
    h=1
    while h<len(a):
        for i in range(0,len(a),2*h):
            for j in range(h):
                u,v=a[i+j],a[i+j+h]
                a[i+j],a[i+j+h]=u+v,u-v
        h*=2
    return a

def main():
    hist=Counter(); peak=None
    for y in product(range(3),repeat=5):
        level=[lowered(mask,y) for mask in range(16)]
        ranks=[]; spectra=[]
        for b in (0,1):
            raw=walsh([int(k==b) for k in level])
            s=sum(bool(z) for z in raw)
            spectra.append(raw)
            ranks.append(s)
            if s:
                for i,z in enumerate(raw):
                    f=Fraction(z,16)
                    assert 2**ceil(log2(s))%f.denominator==0
        hist[tuple(ranks)]+=1
        key=(min(ranks),sum(ranks))
        if peak is None or key>peak[0]:
            peak=key,y,level,ranks,spectra
    print('all physical queries constant within each of the 5 tables: 243')
    print('rank pair histogram',dict(sorted(hist.items())))
    print('largest simultaneous rank, table constants, F3 values in equality-mask order, ranks, unnormalized Walsh spectra:',peak)
if __name__=='__main__': main()
