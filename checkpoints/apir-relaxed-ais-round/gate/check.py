"""One genuine degree-lowering gate with two shared residue blocks and a hidden bit."""
from math import comb, factorial

M = 4
RAW = (1, 2, 1, 2)
WEIGHTS = RAW + (-M,) * len(RAW)
SIZE = 1 << len(WEIGHTS)
D = 3


def walsh(values, p):
    out = values[:]
    stride = 1
    while stride < len(out):
        for start in range(0, len(out), 2 * stride):
            for j in range(start, start + stride):
                a, b = out[j], out[j + stride]
                out[j], out[j + stride] = (a+b) % p, (a-b) % p
        stride *= 2
    return out


def signed_sum(mask, weights):
    return sum(-w if (mask >> i) & 1 else w for i, w in enumerate(weights))


def check_field(p):
    # Each 2-bit raw block represents its residue verbatim. Its degree-zero
    # fiber moments agree. Combining two such blocks gives global strength one.
    mu = [0] * SIZE
    z = [signed_sum(mask, WEIGHTS) % p for mask in range(SIZE)]
    for point in range(SIZE):
        raw = point % (1 << len(RAW))
        total = sum(w for i, w in enumerate(RAW) if (raw >> i) & 1)
        carry, r = divmod(total, M)
        if (point >> len(RAW)).bit_count() != carry:
            continue
        denom = M * comb(len(RAW), carry) * (-2)**D * factorial(D)
        mu[point] = (-1)**(D-r) * comb(D,r) * pow(denom, -1, p) % p
    assert sum(w * v**D for w, v in zip(mu, z)) % p == 1
    full = SIZE - 1
    inv = pow(SIZE, -1, p)
    mu_hat = walsh(mu, p)
    muz_hat = walsh([w*v % p for w,v in zip(mu,z)], p)
    nonzero = [j for j in range(SIZE) if mu[j]]
    direct_offsets = {0, 1, 85, 170, 255}
    tested = 0
    for mask in range(SIZE):
        offsets = [w*((mask >> j) & 1) for j,w in enumerate(WEIGHTS)]
        base = [signed_sum(shift, offsets) % p for shift in range(SIZE)]
        square = walsh([v*v % p for v in base],p)
        cube = walsh([v**3 % p for v in base],p)
        for hidden in (0, 1):
            # P(z,z*x+B)=x*z^3+(3-6*x)*z*B^2-2*B^3 on Boolean x.
            conv = walsh([((3-6*hidden)*mz*b2 - 2*m*b3) % p
                          for mz,b2,m,b3 in zip(muz_hat,square,mu_hat,cube)],p)
            public = [(-1)**u.bit_count() * (hidden + inv*c) % p
                      for u,c in enumerate(conv)]
            if mask in direct_offsets:
                for u, ans in enumerate(public):
                    value = 0
                    for point in nonzero:
                        shift = point ^ u
                        scalar = z[point]
                        y = (scalar * hidden + base[shift]) % p
                        value += mu[point] * (3*scalar*y*y - 2*y**3)
                    assert (-1)**u.bit_count() * value % p == ans
            coefficients = [v*inv % p for v in walsh(public,p)]
            assert coefficients[full] == hidden
            assert all(coefficients[full ^ (1 << j)] == 0 for j in range(len(WEIGHTS)))
            coefficients[full] = 0
            lower = walsh(coefficients,p)
            assert all((a-b) % p == (-1)**u.bit_count()*hidden % p
                       for u,(a,b) in enumerate(zip(public,lower)))
            tested += len(public)
    print(f"F_{p}: {tested} address/offset/hidden-bit triples; degree-8 coefficient recovered, degree-7 residuals vanish")


if __name__ == "__main__":
    for prime in (11, 257):
        check_field(prime)
