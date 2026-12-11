"""Exact finite fibres, integer branch identity, and a bad generic specialization."""
from collections import Counter
from itertools import product
import sympy as sp


def check():
    u, v, t, z, w = sp.symbols("u v t z w")
    jac = sp.Matrix([u, u*v-1]).jacobian([u, v])
    assert sp.expand(jac.det() - u) == 0
    assert sp.expand(v*u - (u*v-1)) == 1
    # Generic inverse (u,v)=(z,(w+1)/z); this is a proof of dominance,
    # not a division in the protocol.
    assert sp.cancel((u*v-1).subs({u:z,v:(w+1)/z}) - w) == 0
    assert sp.expand(v*((t+u)-t) - ((t+u*v-1)-t)) == 1
    print("integer correction 1; active joint Jacobian determinant u; generic inverse verified")

    for p in (2,3,5):
        ml, mr, closure_names, left_at_fixed_seed = [], [], [], []
        checked = 0
        for i in (0,1):
            left, right, joint, names = Counter(),Counter(),Counter(),Counter()
            roles_shared = [Counter(),Counter()]
            for d,r,y in product(range(2),range(p),range(p)):
                active=d^i
                a=(((1-2*i)*r)*active)%p
                b=(a*y-1)%p
                left[a]+=1; right[b]+=1; joint[a,b]+=1
                names[active]+=1
                # The native response is (query)*X in each role. Check each
                # coefficient on every honest seed, including the zero query.
                for j in (0,1):
                    value=(y*a*int(j==i)-b*int(j==i))%p
                    assert value==int(j==i)
                    checked+=1
                for latent in range(p):
                    ql=(latent,(latent+a)%p)
                    qr=(latent,(latent+b)%p)
                    roles_shared[0][ql]+=1; roles_shared[1][qr]+=1
                    assert (y*(ql[1]-ql[0])-(qr[1]-qr[0]))%p==1
            assert set(left)==set(right)==set(range(p)) and joint[0,0]==0
            assert right[(p-1)]>0
            ml.append((left,roles_shared[0])); mr.append((right,roles_shared[1]))
            closure_names.append(names)
            left_at_fixed_seed.append((int(True)^i)*(1-2*i)%p)
        assert ml[0]==ml[1] and mr[0]==mr[1] and closure_names[0]==closure_names[1]
        assert left_at_fixed_seed[0]!=left_at_fixed_seed[1]  # d=1, r=1
        trans=[{(r,(r+i)%p) for r in range(p)} for i in (0,1)]
        assert trans[0].isdisjoint(trans[1])
        for role in (0,1):
            assert {x[role] for x in trans[0]}=={x[role] for x in trans[1]}
        print(f"F_{p}: exact named marginals plain/shared; target-seed draws {4*p*p}; "
              f"physical coefficients {checked}; missing pair (0,0); fixed d,r left {left_at_fixed_seed}")
    # A genuine all-field private candidate with three records and one row per
    # endpoint. Binary recovery holds, odd-prime honest collisions are explicit.
    for p in (2,3,5):
        if p==2:
            total=0
            for i,r,s,d in product(range(3),product(range(2),repeat=3),
                                   product(range(2),repeat=3),product(range(2),repeat=3)):
                right=[(r[j]+int(i==j)+2*s[j])%p for j in range(3)]
                assert sum((a-b)*c for a,b,c in zip(right,r,d))%p==d[i]
                total+=1
            print("three-target masked shift F_2 correct database-seed checks",total)
        else:
            for i in range(3):
                s=[(-pow(2,-1,p)*int(j==i))%p for j in range(3)]
                assert [(int(j==i)+2*s[j])%p for j in range(3)]==[0]*3
            print(f"three-target masked shift F_{p} actual zero/zero honest rows for all three targets")
    assert Counter(x*x%3 for x in range(3))!=Counter(range(3))
    print("identical rational marginal closure is insufficient for privacy over F_3")


if __name__=="__main__":
    check()
