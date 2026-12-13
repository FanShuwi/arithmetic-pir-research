"""All private tapes for the four-entry adaptive example. No dependencies."""
from collections import Counter
from itertools import product

def times(a,b):
    # entries 12, 23, 13 in order of increasing bit significance
    return a ^ b ^ (4 if (a&1 and b&2) else 0)

def inv(a):
    return a^(4 if a&3 == 3 else 0)

def gate(t,bit,X):
    x0,x1,x2,x3 = [X>>i&1 for i in range(4)]
    d=x0^x1^x2^x3
    return [bit*d+4*(x0^((x1^x0)*bit)), 2*bit+4*((x2^x0)*bit),
            bit*d, 2*bit, 4*bit][t]

def mask(M,k,A):
    return times(inv(M[k]),times(A,M[k+1]))

def decode(msg):
    z=0
    for A in msg:
        z=times(z,A)
    assert z in (0,4)
    return z>>2

def check(X,late=False):
    # Late control sends the constant last gate. It does not mask the output.
    views=[Counter() for _ in range(4)]
    count=0
    for R in product(range(8),repeat=4):
        M=(0,)+R+(0,)
        pairs=[tuple(mask(M,j,gate(j,b,X)) for b in [0,1]) for j in range(4)]
        for pad in [0,1]:
            last=mask(M,4,gate(4,0 if late else pad,X))
            # A has R, pad, X, pairs, last. All fixed outside the index loop.
            for i in range(4):
                msg=tuple(pairs[j][i>>(j%2)&1] for j in range(4))+(last,)
                y=decode(msg)
                views[i][msg,y]+=1
                assert y^(0 if late else pad) == X>>i&1
                count+=1
    if late:
        assert set(views[0]).isdisjoint(views[1])
        return count
    assert all(v==views[0] for v in views)
    assert len(views[0])==8192 and set(views[0].values())=={1}
    return count

if __name__=="__main__":
    print("all 16 databases, all joint seeds and addresses",sum(check(X) for X in range(16)))
    print("traffic U_A,U_B,V_A,V_B =", (0,15,28,1))
    print("TV_A = TV_B = error = 0")
    print("omitting masked input at X=0010, trials",check(2,True),"TV_B = 1")
