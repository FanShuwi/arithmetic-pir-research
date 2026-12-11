"""Integer-valued grid separators for growing subset sizes."""
from math import comb, factorial, prod

def separator(k,p):
    P = 1
    while (P*p)**2 <= k:
        P *= p
    j0,d = k%P,k//P
    denominator = factorial(d)
    while denominator % p == 0:
        denominator //= p
    def weight(j):
        value = prod(j-j0-P*l for l in range(d))
        q,r = divmod(value,denominator)
        assert not r
        return q
    values = [weight(j) for j in range(d+1)]
    coeff = []
    while values:
        coeff.append(values[0])
        values = [b-a for a,b in zip(values,values[1:])]
    delta = P-1-j0
    for j in range(k+1):
        gate = sum(comb(delta,P-1-h)*comb(j,h) for h in range(P) if h<=j)
        assert gate == comb(j+delta,P-1)
        assert gate%p == int(j%P==j0)
        assert sum(c*comb(j,i) for i,c in enumerate(coeff) if i<=j)==weight(j)
        assert weight(j)*(gate%p) == weight(k)*int(j==k)
    f = weight(k)
    while f%p==0:
        f //= p
    assert f==1
    return P,d

def scalar_period(p):
    for d in range(52):
        period = 1
        while period <= d:
            period *= p
        assert period <= p * (d + 1)
        for j in range(80):
            for h in range(d + 1):
                assert (comb(j + period, h) - comb(j, h)) % p == 0
    print(f"p={p}, general scalar gate: all binomial basis functions through degree 51 periodic on the tested interval")

if __name__=="__main__":
    for p in (2,3):
        for k in range(1,257):
            separator(k,p)
        P,d = separator(1024,p)
        print(f"p={p}, k=1..256 and 1024: full Lucas gate, integral Newton weights, pure target scale; at 1024 gate degree {P-1}, weight degree {d}")
        scalar_period(p)
