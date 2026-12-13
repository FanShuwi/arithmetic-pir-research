"""Independent algebraic verifier for the split-field rectangle certificates.
Only the Python standard library is needed. No search or random trials.
"""
from pathlib import Path
from functools import lru_cache
from itertools import product
from math import comb
from base64 import b64decode
from bz2 import decompress
import sys

def read_blocks(filename):
    for block in Path(__file__).with_name(filename).read_text().split('>')[1:]:
        header, encoded = block.strip().split('\n',1)
        p,q,s,r,count = header.split()
        raw = decompress(b64decode(''.join(encoded.split()),validate=True))
        x = acc = bits = 0
        ans = []
        for byte in raw:
            acc |= (byte&127)<<bits
            if byte>>7:
                bits += 7
            else:
                assert acc>0
                x += acc
                ans.append(x)
                acc = bits = 0
        assert not bits and len(ans)==int(count)
        yield tuple(map(int,p)),tuple(map(int,q)),int(s),int(r),ans

def rotations(blocks):
    for steps in product(*(range(0,n,n&-n) for n in blocks)):
        new = []
        for n,h in zip(blocks,steps):
            base = len(new)
            new.extend(base+(j+h)%n for j in range(n))
        yield tuple(new)

def bit_permutations(P,Q):
    q = sum(Q)
    for left,right in product(rotations(P),rotations(Q)):
        yield [1<<(i*q+j) for i in left for j in right]

def canonicalizer(P,Q):
    # The rotations permute bits inside each block, including power exponents.
    # A nonzero exponent equal to the field size minus one remains that value.
    permutations = tuple(bit_permutations(P,Q))
    @lru_cache(maxsize=750000)
    def image(y):
        if not y:
            return 0
        positions = []
        while y:
            positions.append((y & -y).bit_length()-1)
            y &= y-1
        return min(sum(perm[i] for i in positions) for perm in permutations)
    return image

class Powers:
    """Powers are packed together, preserving both 0 and positive multiples."""
    def __init__(self,blocks):
        self.blocks = blocks
        self.all = (1<<sum(blocks))-1
        self.digits = []
        mask = []
        for n in blocks:
            start = len(self.digits)
            m = (1<<n)-1
            mask.append(m<<start)
            self.digits.extend((start,m,1<<i) for i in range(n))
        self.mask = tuple(mask)
        self.tables = []
        for a,m,b in self.digits:
            self.tables.append(tuple((h&~(m<<a)) | (((((h>>a)&m)+b-1)%m+1)<<a)
                                     for h in range(self.all+1)))
    def negative(self,v):
        # Exponent on a free seed is always the least nonnegative representative.
        return sum(c & ~v for c in self.mask if v&c)
    def exceptions(self,v):
        return sum(1<<j for j,c in enumerate(self.mask) if (v&c)==c)
    def sums(self,indices):
        t = 0
        for k in indices:
            t = self.tables[k][t]
        u = [self.negative(t)]
        for k in indices:
            add = self.tables[k]
            u.extend([add[x] for x in u])
        return u

def verify(P,Q,s,r,seeds):
    p,q = sum(P),sum(Q)
    assert min(P)>s and min(Q)>r
    U,V = Powers(P),Powers(Q)
    image = canonicalizer(P,Q)
    residual = set()
    degree = repairs = failed = total = 0
    for E in seeds:
        assert 0<E<(1<<(p*q)) and image(E)==E
        cells = [h for h in range(p*q) if E>>h&1]
        rows = U.sums([i//q for i in cells])
        cols = V.sums([i%q for i in cells])
        assert rows[0].bit_count()<=s and cols[0].bit_count()<=r
        # Expand the shifted seed in full powers. j indexes removed cells.
        masks = [E]
        for h in cells:
            masks.extend([z^(1<<h) for z in masks])
        m = len(masks)-1
        degree = max(degree,len(cells))
        total += m+1
        live = bytearray([1])*(m+1)
        for j in range(m+1):
            if not live[j] or cols[j].bit_count()<=r:
                continue
            if rows[j].bit_count()<=s:
                # Add the indicated right monomial. It toggles every superset
                # of j with exactly the already computed row/column powers.
                repairs += 1
                h = j
                while h<=m:
                    live[h] ^= 1
                    h = (h+1)|j
                continue
            failed += 1
            # All exponents are forced by the remaining cells modulo field
            # size minus one. Retain every exception to the least representative.
            x = (image(masks[j]),U.exceptions(rows[j]),V.exceptions(cols[j]))
            if x in residual:
                residual.remove(x)
            else:
                residual.add(x)
    assert residual == {(0,(1<<len(P))-1,(1<<len(Q))-1)}, (len(residual),list(residual)[:4])
    print('OK',P,Q,'degrees',s,r,'seeds',len(seeds),'mask degree',degree,
          'subsets',total,'repairs',repairs,'residual terms',failed,flush=True)
    image.cache_clear()
    return (p,q,s,r)

def costs(rects,n,k):
    for i in range(n//2+1):
        p,q=n-i,i
        if q<=k:
            continue
        if q==k+1: # Hasse edge from MATRICES section 2
            assert p<(k+1)*(1<<q)
        else:
            assert (p,q,k,k) in rects
    reply=sum(comb(n,i) for i in range(k+1))
    for e in [1,3]:
        print('n,k,e',n,k,e,'up bits each',n*n,'down words each',reply,
              'total bits',2*(n*n+e*reply),'total whole words',2*((n*n+e-1)//e+reply))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    for n in [14,15]:
        cases = read_blocks('block%d.txt'%n)
        rects = set(verify(*entry) for entry in cases)
        costs(rects,n,2)
