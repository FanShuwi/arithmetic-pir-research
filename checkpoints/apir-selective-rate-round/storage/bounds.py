"""Rational intervals for the entropy exponents; no float accept tests."""
from fractions import Fraction as F


def ln_bounds(x):
    # ln(x)=2 atanh((x-1)/(x+1)). Reduce to [1,2] first.
    x = F(x)
    assert 0 < x <= 2
    if x < 1:
        y, k = x, 0
        while y < 1:
            y *= 2
            k += 1
        small, large = ln_bounds(y)
        a, b = ln_bounds(2)
        return small - k*b, large - k*a
    z = (x-1)/(x+1)
    u = sum(2*z**j/j for j in range(1,69,2))
    return u, u+2*z**69/69/(1-z*z)


def entropy(x):
    l2, u2 = ln_bounds(2)
    lx, ux = ln_bounds(x)
    ly, uy = ln_bounds(1-x)
    return (-ux*x-uy*(1-x))/u2, (-lx*x-ly*(1-x))/l2


def show(name, bounds):
    lo, hi = bounds
    k = 10**17
    a, b = int(lo*k), int(hi*k)+1
    assert 0 <= lo <= hi and b-a <= 2
    print(name, a, b, "in units of 10^-17")


def main():
    a, b = entropy(F(1,3))
    # log_2(3) = h(1/3)+2/3
    eta = (a/2+(a+F(2,3))/3, b/2+(b+F(2,3))/3)
    tau = F(1,2**14)
    alpha = entropy(6*tau)
    e, f = entropy(F(1,2)-tau)
    rho = ((1-f)/256,(1-e)/256)
    time = tuple(eta[i]+alpha[i]+F(1,256) for i in range(2))
    zeta = F(1,2**40)
    for label, pair in [("eta",eta),("alpha",alpha),("rho",rho),("main work",time)]:
        show(label,pair)
    assert eta[1] < F(988,1000) and alpha[1] < F(48,10000)
    assert time[1] < F(997,1000)
    assert rho[0] > F(1,2**35) > zeta
    assert entropy(F(1,256))[1] < F(1,24)
    assert F(3**25,4**25) < F(1,2**10)
    print("all strict exponent, storage and local Gram checks passed")


if __name__ == "__main__":
    main()
