"""GF(2) full-slope test with one honest quadratic term; also verify the linear exception."""
from hashlib import sha256
from itertools import combinations, product
import numpy as np

from certificate import SIEVE, UNITS


GROUP_SIZES = (2,4,3,4,6,3,2,5,3,4,7,3,2)
COEFFICIENTS = (20,2,27,27,15,21,29,0,12,23,21,5,17)


def bitset(x):
    return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')


def quadratic_case():
    # The 48 binary address bits are tied into 13 groups solely on the database support.
    # The ambient unimodular matrix's first row has one linear coefficient on the first
    # representative of each group, and one quadratic term on the first two reps.
    depth = len(GROUP_SIZES)
    assert sum(GROUP_SIZES)==48
    ids = np.arange(1<<depth)
    bits = np.array([(ids>>j)&1 for j in range(depth)])
    sieve = np.array(SIEVE)[np.array(GROUP_SIZES) @ bits]
    q = 1 + np.array(COEFFICIENTS) @ bits + bits[0]*bits[1]
    all_bits = (1<<len(ids))-1
    variables = [bitset(row) for row in bits]
    echelon = {}

    def add(row):
        while row:
            j = row.bit_length()-1
            if j in echelon:
                row ^= echelon[j]
            else:
                echelon[j] = row
                break

    def multiply(factors):
        row = all_bits
        for factor in factors:
            row &= factor
        return row

    for d in range(6):
        for chosen in combinations(variables,d):
            add(multiply(chosen))
    for u in (0,*UNITS):
        for residue in range(30):
            row = bitset((q+u*sieve)%30 == residue)
            for w in (all_bits,*variables):
                add(row&w)

    assert 0 not in echelon
    witness = 1
    for j,row in sorted(echelon.items()):
        if (row&witness).bit_count()%2:
            witness |= 1<<j

    def check(row):
        assert (row&witness).bit_count()%2 == 0
    # Recheck each physical row type directly. An ordinary squarefree monomial of
    # original degree <=4 restricts to a squarefree product of <=4 latent variables.
    for d in range(5):
        for chosen in combinations(variables,d):
            monomial = multiply(chosen)
            for w in (all_bits,*variables):
                check(monomial&w)
                check((all_bits^monomial)&w)
    for u in (0,*UNITS):
        for residue in range(30):
            bucket = bitset((q+u*sieve)%30 == residue)
            for w in (all_bits,*variables):
                check(bucket&w)
    raw = witness.to_bytes(len(ids)//8,'little')
    assert witness&1 and witness.bit_count()==1892 and len(echelon)==3770
    print('Quadratic q, all eight units, 8192 actual restricted records, ambient 2^48')
    print('F_2 rank',len(echelon),'rank with target',len(echelon)+1,
          'target',witness&1,'support',witness.bit_count())
    print('SHA-256 of 1024-byte little-endian witness:',sha256(raw).hexdigest())


def multiply16(a,b):
    ans = 0
    while b:
        if b&1:
            ans ^= a
        b >>= 1
        a <<= 1
        if a&16:
            a ^= 0b10011
    return ans


def linear_case():
    # F16 = F2[t]/(t^4+t+1), and t has multiplicative order 15.
    powers = [1]
    for _ in range(15):
        powers.append(multiply16(powers[-1],2))
    assert powers[-1]==1 and len(set(powers[:15]))==15
    slopes = (1,7,11,17)
    patterns = list(product((0,1),repeat=2))
    def exponent(pair):
        return next(h for h in range(15) if (h%3,h%5)==pair)
    # 4 by 4 character table, columns actual slopes, desired filter delta_(0,0).
    table = [[powers[(u*exponent(pair))%15] for u in slopes]+[int(pair==(0,0))]
             for pair in patterns]
    for j in range(4):
        i = next(i for i in range(j,4) if table[i][j])
        table[j], table[i] = table[i],table[j]
        inv = next(x for x in range(1,16) if multiply16(x,table[j][j])==1)
        table[j] = [multiply16(x,inv) for x in table[j]]
        for i in range(4):
            if i!=j:
                u = table[i][j]
                table[i] = [a^multiply16(u,b) for a,b in zip(table[i],table[j])]
    coefs = [r[-1] for r in table]
    for q in range(30):
        for s in set(SIEVE):
            result = 0
            for u,c in zip(slopes,coefs):
                t = (q+u*s)%30
                select = 1 ^ (q%2) ^ (t%2) # reachable via weights 1 and q mod 2
                result ^= multiply16(c,powers[t%15])*select
            assert result == (powers[q%15] if s==0 else 0)
    print('For linear q mod 2, four simultaneous right slopes recover the target.')
    print('Four F16 coefficient codes:',coefs,'all 30 q residues and eight sieve patterns checked.')


if __name__=='__main__':
    quadratic_case()
    linear_case()
