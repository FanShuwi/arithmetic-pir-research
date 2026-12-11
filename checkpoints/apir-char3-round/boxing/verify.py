"""Exact local tests on F3, no external dependencies. Run with python3 verify.py."""
from itertools import product
from math import comb
from functools import lru_cache

def signs(mask, index):
    return (-1) ** ((mask >> index) & 1)

def walsh(values):
    n = len(values)
    v = values[:]
    step = 1
    while step < n:
        for start in range(0, n, 2 * step):
            for j in range(start, start + step):
                x, y = v[j], v[j + step]
                v[j], v[j + step] = (x + y) % 3, (x-y) % 3
        step *= 2
    return [x * pow(n, -1, 3) % 3 for x in v]

def majority(wires):
    threshold = len(wires) // 2 + 1
    # Coefficients of the exact independent Bernoulli counting polynomial.
    pmf = [1]
    for x in wires:
        new = [0] * (len(pmf) + 1)
        for j, w in enumerate(pmf):
            new[j] += w*(1-x)
            new[j+1] += w*x
        pmf = [t % 3 for t in new]
    return sum(pmf[threshold:]) % 3

def block_result(bits, pads, d):
    m = len(bits)
    l = 2*d+1
    increments = []
    for i in range(m):
        wires = [bits[i] + pads[l*i+j] for j in range(l)]
        vals = [majority(wires[:2*e+1]) for e in range(d+1)]
        increments.append([vals[0]] + [y-x for x,y in zip(vals,vals[1:])])
    poly = [1] + [0]*d
    for inc in increments:
        poly = [sum(poly[j]*inc[t-j] for j in range(t+1)) % 3
                for t in range(d+1)]
    return sum(poly) % 3

def check(bits, pads, d):
    width = len(pads)
    table = []
    for u in range(1<<width):
        signed = [signs(u,j)*b for j,b in enumerate(pads)]
        table.append(block_result(bits,signed,d))
    f = walsh(table)
    assert f[0] == int(all(bits)), (bits,pads,f)
    assert all(value == 0 for mask,value in enumerate(f)
               if 0 < mask.bit_count() <= d)
    return 1

def digits(t):
    return 0 if not t else t%3 + digits(t//3)

# Active flat univariate is the Bernstein extension of Boolean majority on
# 2d+1 repeated copies. Coefficient of t^k in that polynomial.
def diagonal_flat(d):
    return [(sum(comb(2*d+1,j)*comb(2*d+1-j,k-j)*(-1)**(k-j)
                 for j in range(d+1,k+1))) % 3 for k in range(2*d+2)]

if __name__ == "__main__":
    cases=0
    # exhaustive independent single-letter pads through d=2
    for d in (1,2):
        for bit in (0,1):
            for pad in product(range(3),repeat=2*d+1):
                cases += check([bit],pad,d)
    # All six-pad assignments for the two-letter degree-four truncation.
    for bits in product(range(2), repeat=2):
        for pad in product(range(3),repeat=6):
            cases += check(bits,pad,1)
    print("positive block Fourier tests (all pads/bits at the stated sizes):",cases)
    for d in range(1,51):
        co = diagonal_flat(d)
        assert sum(co)%3==1
        assert all(digits(k)<=d for k,b in enumerate(co) if b)
        minimal = (1+(d+1)%2) * 3**((d+1)//2)-1
        assert digits(minimal)==d+1
    print("ordinary flat nonzero terms have ternary digit weight <= d at d=1..50")
    # Compression attempt on a complete 4-axis shifted scalar, K=F3,
    # with q-dependent denominators avoided by selecting the first axis.
    # A nontrivial q-dependent agreed normalized weight can be arbitrary.
    d,s=2,4
    mu=[(2*i+i//3+1)%3 for i in range(1<<s)]
    mu[0] += (1-sum(mu))%3
    theta=(1,0,0,0)
    co=diagonal_flat(d)
    flat=lambda y: sum(c*pow(y,j,3) for j,c in enumerate(co))%3
    vals=[]
    for u in range(1<<s):
        vals.append(sum(mu[q]*flat(sum(t*signs(q^u,j) for j,t in enumerate(theta))
                                  *pow(sum(t*signs(q,j) for j,t in enumerate(theta))%3,-1,3))
                        for q in range(1<<s))%3)
    spectrum=[(j,x) for j,x in enumerate(walsh(vals)) if x]
    assert vals[0]==1 and all(j.bit_count()<=d for j,x in spectrum)
    print("honest bad letter, original flat slice: value at 0 =",vals[0],
          "Walsh support (index, coefficient) =",spectrum)
