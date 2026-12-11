"""Two different bounds at exactly the same public binary-field parameters."""
from math import comb, isqrt

n = 1024
N = 1 << n
b = N.bit_length()
assert max(2, isqrt(b // b.bit_length())) == 9
# The first primes at and after the generator's threshold 9 are 11 and 13.
p, q, m = 11, 13, 8000
L = p * q - 1
assert comb(m - 1, L) < N <= comb(m, L)
U = 4 * (comb(m, p-1) + comb(m, q-1))
g = 2**(q-1) - 1
assert N * 5**g < 6**g
assert 2**895 * (U + 895) < N
assert 2**896 * (U + 896) >= N
print("N=2^1024, p=11, q=13, L=142, m=8000; exact U =", U)
print("All physical endpoint counts allow two per role (rho<11/10); shared-answer entropy forces equal width >=895.")
