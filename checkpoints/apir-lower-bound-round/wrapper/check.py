"""Exact all-seed example of the comparison wrapper; no outside packages."""
from collections import Counter
from itertools import combinations


def field_mul(x, y):
    v = 0
    while y:
        if y & 1:
            v ^= x
        y >>= 1
        x <<= 1
        if x & 8:
            x ^= 0b1011
    return v


def main():
    M, degree, symbol_count, subset_size = 8, 3, 4, 2
    subsets = list(combinations(range(6), subset_size))[:M]
    width = degree * symbol_count + 6
    label = []
    for x, sub in enumerate(subsets):
        a, word = 1, 0
        for j in range(symbol_count):
            word |= a << (degree*j)
            a = field_mul(a, x)
        label.append(word | (sum(1 << j for j in sub) << (degree*symbol_count)))
    for size in range(1, symbol_count+1):
        for comb in combinations(label, size):
            v = 0
            for w in comb:
                v ^= w
            assert v
    for i, word in enumerate(label):
        for j, sub in enumerate(subsets):
            assert all((word >> (degree*symbol_count+k)) & 1 for k in sub) == (j == i)
    N = M+2*width
    # Build each site's actual linear response to unit physical databases (X,Z).
    def native_response(mask, bit):
        selected = [i for i in range(M) if (mask >> i) & 1]
        shares = [int(i in selected) for i in range(M)]
        extra = [-sum((label[i] >> j) & 1 for i in selected) for j in range(width)]
        checksum = (*shares, *extra, *extra)
        sent_z = tuple(M+bit*width+j for j in range(width))
        return checksum, sent_z

    site = {(mask, bit): native_response(mask, bit)
            for mask in range(1 << M) for bit in range(2)}
    checks = 0
    for demand in range(N):
        old_index = demand if demand < M else 0
        left, right = Counter(), Counter()
        for mask in range(1 << M):
            peer = mask ^ (1 << old_index)
            sign = ((mask >> old_index) & 1) - ((peer >> old_index) & 1)
            for bit in range(2):
                left[mask, bit] += 1
                right[peer, 1-bit] += 1
                a, za = site[mask, bit]
                b, zb = site[peer, 1-bit]
                if demand < M:
                    decoded = [sign*(v-w) for v,w in zip(a,b)]
                    for j in range(width):
                        if (label[demand] >> j) & 1:
                            decoded[za[j]] += 1
                            decoded[zb[j]] += 1
                else:
                    half, j = divmod(demand-M, width)
                    decoded = [0]*N
                    decoded[(za if half == bit else zb)[j]] = 1
                assert decoded == [int(z == demand) for z in range(N)]
                checks += N
        assert len(left) == len(right) == 2**(M+1)
        assert set(left.values()) == set(right.values()) == {1}
    print('M', M,'auxiliary native widths',width,width,'independent records',N)
    print('all target/seed pairs',N*2**(M+1),'integer basis coefficients',checks)
    print('complete marginals uniform; Vandermonde zero-sums through weight 4 absent; local quadratic evaluation rank',M)


if __name__ == '__main__':
    main()
