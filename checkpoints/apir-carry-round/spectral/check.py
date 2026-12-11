"""Dyadic cyclotomic contrasts, computed in Z[T]/(T^8+1)."""
from itertools import combinations, product

def basis(j, sign=1):
    j %= 16
    return tuple(sign * (1 if j<8 else -1) * (i == j%8) for i in range(8))

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def mult(a,b):
    c = [0]*8
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[(i+j)%8] += x*y*(1 if i+j<8 else -1)
    return tuple(c)

def shift_phase(addr, names, weights):
    return sum(addr[s]*t for s,t in zip(names,weights)) % 16

def main():
    names = [frozenset([4,i]) for i in range(4)]
    coords = [frozenset(), *(frozenset([i]) for i in range(5)), *names]
    assert len(coords)==10 and 1 << len(coords).bit_length()==16
    weights = [3,5,7,11]
    addresses = {s:15 for s in coords}
    points = list(product(range(2),repeat=4))
    zero = (0,)*8
    one = basis(0)
    dual = {}
    phase = {}
    for x in points:
        digits = (*x,1)
        direction = {s:int(all(digits[j] for j in s)) for s in coords}
        end = {s:(addresses[s]+direction[s])%16 for s in coords}
        p = (shift_phase(end,names,weights)-shift_phase(addresses,names,weights))%16
        assert p==sum(t*b for t,b in zip(weights,x))%16
        phase[x]=basis(p)
        # Left axes 0,1. Right axes 2,3 use (g(1),-g(0)).
        u = basis(0,(-1)**(x[0]+x[1]))
        for j in (2,3):
            u = mult(u,basis(weights[j]) if x[j]==0 else basis(0,-1))
        dual[x]=u
    checks=0
    for S in [(),(0,),(1,),(2,),(3,)]:
        for side in (0,1):
            total=zero
            for x in points:
                if all(x[j] for j in S):
                    total=add(total,mult(dual[x],phase[x] if side else one))
            assert total==zero
            checks+=1
    assert dual[(0,0,0,0)]!=zero
    # Boundary: three axes, degrees one each, parity phase. The Walsh sum
    # for 8 delta_000 uses the characters of weights 0,1 and their complements.
    for x in product(range(2),repeat=3):
        q=1+sum((-1)**b for b in x)
        h=q+(-1)**sum(x)*q
        assert h==8*int(not any(x))
    print("Primitive order-16 test over the integers: 4 overlapping names, 16 true wrapped edges")
    print(f"{checks} weighted tensor pairings zero; target coefficient {dual[(0,0,0,0)]}")
    print("Three-axis sharp boundary: 8 Walsh identities; integer scale 8")
if __name__ == "__main__":
    main()
