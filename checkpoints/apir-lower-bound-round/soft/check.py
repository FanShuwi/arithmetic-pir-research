"""Check the protected-target flag calculation by two exact methods."""
from fractions import Fraction
from itertools import product


def rank(values):
    basis = {}
    for item in values:
        while item:
            lead = item.bit_length() - 1
            if lead not in basis:
                basis[lead] = item
                break
            item ^= basis[lead]
    return len(basis)


def surjection(outputs, inputs):
    if outputs > inputs:
        return Fraction(0)
    out = Fraction(1)
    for j in range(outputs):
        out *= 1 - Fraction(2**j, 2**inputs)
    return out


def test(r, s, c, t):
    # W/<e_i>: common C, one shared lift ū, then disjoint side complements.
    lengths = (max(0, r-t), max(0, s-t))
    h = max(lengths)
    x, y = r-c-1, s-c-1
    assert h > 0 and min(x, y) >= 0
    mask = [(1 << d) - 1 for d in lengths]
    exact = 0
    count = 0
    predicted = Fraction(0)
    symbols = range(1 << h)
    for common in product(symbols, repeat=c):
        cr = rank(common)
        prob = Fraction(2**cr, 2**h)
        for d, m, extra in zip(lengths, mask, (x, y)):
            prob *= surjection(d-rank(v & m for v in common), extra)
        predicted += prob
        for z, *others in product(symbols, repeat=1+x+y):
            count += 1
            # Accepted iff actual local kernels have the required sizes AND
            # an element of the original decomposition coset survives both.
            if rank((*common, z)) != cr:
                continue
            left = (*common, z, *others[:x])
            right = (*common, z, *others[x:])
            if all(rank(a & m for a in side) == d
                   for side, m, d in zip((left, right), mask, lengths)):
                exact += 1
    predicted /= 2**(h*c)
    actual = Fraction(exact, count)
    assert actual == predicted
    assert actual >= Fraction(1, 8*2**max(0,max(r,s)-c-t))
    print((r,s,c,t), 'flags', count, 'success', actual)


if __name__ == '__main__':
    for parameters in ((4,3,0,3), (5,3,0,3), (5,4,1,3), (5,4,2,3), (5,5,3,3)):
        test(*parameters)
