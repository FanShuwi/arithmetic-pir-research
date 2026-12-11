"""Verify the explicit five-bit packet, including every full compressed query seed."""
from itertools import combinations

N = 32
variables = [0] + [1 << j for j in range(5)]
variables += [(1 << j) | (1 << k) for j, k in combinations(range(5), 2)]


def features(x):
    return sum(1 << j for j, v in enumerate(variables) if x & v == v)


def cell(x):
    return int(x.bit_count() > 2)


def indicator_polynomial(x, z):
    if cell(z):
        x, z = x ^ 31, z ^ 31
    w = z.bit_count()
    if w == 2:
        return int(x & z == z)
    if w == 1:
        return int(bool(x & z)) * ((1 + (x & ~z).bit_count()) % 2)
    wt = x.bit_count()
    return (1 + wt + wt * (wt - 1) // 2) % 2


def coefficients(z):
    values = [indicator_polynomial(x, z) for x in range(N)]
    for j in range(5):
        for x in range(N):
            if x & (1 << j):
                values[x] ^= values[x ^ (1 << j)]
    assert all(not v or x in variables for x, v in enumerate(values))
    return sum(values[v] << i for i, v in enumerate(variables))


def all_masks():
    # Truth-table bit number r represents the entire 16-coordinate seed r.
    count = 1 << len(variables)
    total = (1 << count) - 1
    coordinate = [total // ((1 << (2 << j)) - 1) * (((1 << (1 << j)) - 1) << (1 << j))
                  for j in range(len(variables))]
    return total, coordinate


def main():
    total, coordinate = all_masks()
    masks = [coefficients(z) for z in range(N)]
    signed_cases = 0
    for x in range(N):
        offset = features(x)
        for z, mask in enumerate(masks):
            right = left = 0
            for j, truth in enumerate(coordinate):
                if mask >> j & 1:
                    right ^= truth
                    left ^= truth ^ (total if offset >> j & 1 else 0)
            delta = int(x == z)
            same = int(cell(x) == cell(z))
            q = indicator_polynomial(x, z)
            assert q == ((mask & offset).bit_count() & 1)
            assert same * (1 - (-1) ** q) == 2 * delta
            if same:
                assert (right ^ left) == (total if delta else 0)
                if delta:
                    # Left-minus-right = +1 when right=0, and -1 when right=1.
                    assert (left & (total ^ right)) == (total ^ right)
                    assert (right & (total ^ left)) == right
            signed_cases += 1
    print("Quadratic coefficient masks, in ascending column order (hex):")
    print(" ".join(f"{mask:04x}" for mask in masks))
    print("Integer matrix identities:", signed_cases)
    print("Full 16-bit pads:", 1 << len(variables))
    print("Target/column/pad cases:", signed_cases << len(variables))
    print("Uploads 16,16; replies 2,2; same circuit on both sites.")


if __name__ == "__main__":
    main()
