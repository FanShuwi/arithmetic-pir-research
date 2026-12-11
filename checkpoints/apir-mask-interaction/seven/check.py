"""Independent finite checks for the fixed pooled seven-set audit (no imports from the archive)."""
from collections import defaultdict
from itertools import combinations, product
from math import comb, gcd


PIVOT = (2, 1, 0, 1, 2, 0, 0, 0)


def quotient(pattern, mismatch):
    return 2 * pattern + (1 - (mismatch >> PIVOT[pattern] & 1))


def leaf_components():
    """Reconstruct the component of the right target using all possible mismatches."""
    checked = 0
    for selected in range(8):
        graph = defaultdict(set)
        for mismatched in range(1, 8):
            for right in range(8):
                if (right ^ selected) & ~mismatched:
                    continue
                left = right ^ mismatched
                a = quotient(right, mismatched)
                b = quotient(left, mismatched) + 16
                graph[a].add(b)
                graph[b].add(a)
                checked += 1
        origin = quotient(selected, 0)
        reached, todo = {origin}, [origin]
        while todo:
            for neighbor in graph[todo.pop()] - reached:
                reached.add(neighbor)
                todo.append(neighbor)
        assert origin + 16 not in reached
        for vertex, neighbors in graph.items():
            assert all((vertex in reached) == (b in reached) for b in neighbors)
    assert checked == 8 * (3 ** 3 - 1)
    print(f"All eight binary leaf cuts derived by connectivity; {checked} off-target mismatch/pattern cases.")


def seven_check():
    checked = 0
    for js in product(range(8), repeat=4):
        active2, active3 = True, True
        bscale, tscale = 1, 1
        for pos, j in enumerate(js):
            bweight = 2*comb(j, 3) - 4*comb(j, 2) + 5*j - 5 if pos % 2 == 0 else j - 3
            gate = j if pos % 2 == 0 else comb(j, 3)
            bscale *= bweight
            active2 &= gate % 2 == 1
            tscale *= comb(j, 2) - 2*j + 2
            tg = (j + comb(j, 2)) % 3
            assert tg in (0, 1)
            active3 &= tg != 0
        right_row_active = int(all(j == 7 for j in js))
        for matches in range(4):
            target = right_row_active * int(matches == 3)
            assert bscale * int(active2) * int(matches == 3) == 64**2 * target
            for sign in (-1, 1):
                shift = sign * int(active3) * (matches - 1)
                for c in range(3):
                    cp = (c + shift) % 3
                    # Each column is first placed in its *own* color.
                    # Client selects the requested right color (any d).
                    for d in range(3):
                        selection = [int(cc == d) - int(d == 2) for cc in (0, 1)]
                        left_count = selection[cp] if cp < 2 else 0
                        right_count = selection[c] if c < 2 else 0
                        outcome = tscale * (2 * comb(matches, 2) - matches) * (right_count - left_count)
                        # For the target, d is fixed as its own right color.
                        if not target or d == c:
                            assert outcome == 3 * 81**2 * target
                            checked += 1
    print(f"Two outer pairs: all 4096 overlap profiles and four suffix counts; {checked} signed ternary readouts.")


def honest_line():
    # Fixed 14-point ground set, two seven-set coordinates, alphabet of size two.
    s, m = 14, 2
    target = tuple(range(7))
    source = [(a,) for a in range(s)] + list(combinations(range(s), 2))
    source_width = len(source)
    binary_dim = s * comb(s, 3) * (3*m - 2)
    address_dim = source_width**2 * (1+3*m)
    G = 3**address_dim
    width = (G-1).bit_length()
    M = 1 << width
    # The target uses the same seven-set twice, with suffix (0,0,0).
    # Constant suffix has coefficient -1, each requested symbol coefficient 1.
    mask = [int(set(S).issubset(target)) for S in source]
    suffix = [-1, 1, 0, 1, 0, 1, 0]
    digits = [a*b*c for a in mask for b in mask for c in suffix]
    # A nonzero raw state: all digits are one. Calculate its complete orbit
    # state numbers by a streaming block conversion, independent of basis-order tricks.
    # Repeated big-int times 3 can be avoided by chunking, still exact.
    def chunk_pack(ds):
        from itertools import islice
        it = iter(ds)
        total = 0
        sz = 0
        while small := list(islice(it, 40)):
            v = 0
            for digit in small:
                v = 3*v + digit
            total = total * 3**len(small) + v
            sz += len(small)
        assert sz == address_dim
        return total
    states = [chunk_pack(((1 + d*f) % 3 for d in digits)) for f in (0, 1, -1)]
    assert len(set(states)) == 3
    ring, sizes = [], []
    for u in sorted(states):
        group = [u] + ([u+G] if u+G < M else [])
        sizes.append(len(group))
        ring.extend(group)
    stride = max(sizes)
    shifted = ring[stride:]+ring[:stride]
    assert sorted(ring) == sorted(shifted) and all(x%G != y%G for x,y in zip(ring, shifted))
    assert 2*stride <= len(ring)
    A = 8*m*sum(comb(s,d) for d in range(4))*(1+s) + 2*(3*m+3*m*m)*(1+s+comb(s,2))**2
    assert (binary_dim + width, A) == (142704,517296)
    assert gcd(64**2, 3*81**2) == 1
    print(f"Actual 14-point ternary line: {address_dim} raw trits, ascending state-block sizes {sizes}; all {len(ring)} slots permute to a different state.")
    print(f"One outer pair, m=2: U={binary_dim+width}, A={A}, total={2*(binary_dim+width+A)}; N={m**3*comb(s,7)**2}.")


def four_axis():
    """One nonzero honest mask and all one-pivot histograms on both roles."""
    x = (0,)*4
    zlist = list(product(range(2), repeat=4))
    for flip in (False,True):
        for axis in range(4):
            bins = defaultdict(int)
            for z in zlist:
                bits = [int(k<2)*z[k] ^ int(flip and z[k] != x[k]) for k in range(4)]
                pattern = sum(b<<k for k,b in enumerate(bits))
                bins[pattern,z[axis]] += (-1)**sum(z)
            assert all(total==0 for total in bins.values())
    print("Four-axis nonconstant honest edge: all rows vanish for both roles, all four pivot choices, target coefficient +1.")


if __name__ == '__main__':
    leaf_components()
    seven_check()
    honest_line()
    four_axis()
