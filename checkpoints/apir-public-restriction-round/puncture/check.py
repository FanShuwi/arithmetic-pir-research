"""Small private triangular code and exterior-power basis matching, exact."""
from itertools import combinations
from collections import Counter
from fractions import Fraction


def rank(vs):
    pivots = {}
    for v in vs:
        while v:
            j = v.bit_length()
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
    return len(pivots)


def innovation(left, right, mask):
    l = [v & mask for v in left]
    r = [v & mask for v in right]
    return rank(l+r)-min(rank(l),rank(r))


def mib(js):
    return sum(1 << j for j in js)


def matching(T, K):
    blocks = list(combinations(range(len(T)), K))
    legal = [[i for i, I in enumerate(blocks)
              if rank([T[a] & mib(J) for a in I]) == K] for J in blocks]
    reverse = {}
    def add(j, seen):
        for i in legal[j]:
            if i in seen:
                continue
            seen.add(i)
            if i not in reverse or add(reverse[i], seen):
                reverse[i] = j
                return True
        return False
    assert all(add(j, set()) for j in range(len(blocks)))
    forced = sum(j not in legal[j] for j in range(len(blocks)))
    counts = Counter(a for i in reverse for a in blocks[i])
    assert len(set(counts.values())) == 1 and len(reverse) == len(blocks)
    print("compound basis matching", K, len(blocks), "unusable principal minors", forced,
          "all target selection probabilities", Fraction(counts[0], len(blocks)))


def main():
    B, m = 4, 2
    N = B*m
    allbits = (1 << N)-1
    true_labels = [(j+1) % N for j in range(N)]
    coeff = [1<<j for j in range(B)] + [0b0111, 0b1111, 0b1110, 0b1001]
    # X[physical] = sum of up to one genuine Y per intrinsic block.
    T = [0]*N
    inv = []
    for j in range(N):
        b = j % B
        assert (coeff[j] >> b) & 1
        prev = [a for a in range(B) if a != b and coeff[j] & (1 << a)]
        T[true_labels[j]] = (1 << j) | mib(prev)
        unit = [int(v == true_labels[j]) for v in range(N)]
        inv.append([unit[v]-sum(inv[a][v] for a in prev) for v in range(N)])
    assert rank(T) == N
    matching(T, 3)
    site = []
    for q in range(1<<N):
        site.append([[sum(inv[j][v] for j in range(b,N,B) if q & (1<<j))
                      for v in range(N)] for b in range(B)])
    hist = Counter()
    private_supports = []
    for j in range(N):
        b = j % B
        marginal = Counter()
        for seed in range(m):
            flips = [j if a==b else a if (coeff[j] >> a)&1 else seed*B+a
                     for a in range(B)]
            shift = mib(flips)
            for q in range(1<<N):
                r=q^shift
                marginal[r]+=1
                assert all(sum((1-2*((q >> flips[a])&1))*(site[r][a][v]-site[q][a][v])
                               for a in range(B) if coeff[j] & (1<<a)) == (v==true_labels[j])
                           for v in range(N))
                left=[q & mib(range(a,N,B)) for a in range(B)]
                right=[r & mib(range(a,N,B)) for a in range(B)]
                d=innovation(left,right,allbits)
                hist[d]+=1
                assert d>=(B+1)//2
                assert innovation(left,right,allbits^shift)==0
                restricted=mib(range(b,N,B))
                assert T[true_labels[j]] & restricted == 1<<j
                assert innovation(left,right,restricted)<=1
        assert marginal==Counter({q:m for q in range(1<<N)})
        private_supports.append(len(marginal))
    print("true target/seed edges", sum(hist.values()), "unrestricted d", sorted(hist.items()))
    print("named uniform marginal sizes", private_supports,
          "integer physical coefficient checks", N*sum(hist.values()))
    print("removing changing Y columns yields equal banks; individual Y-block cuts preserve two independent targets on all their edges")


if __name__=='__main__':
    main()
