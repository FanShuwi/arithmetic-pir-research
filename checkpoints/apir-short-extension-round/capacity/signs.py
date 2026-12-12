"""Rational check of the sign readout with imperfect support and errors.
The signs use two bits per record, the label alphabet is the additive F4.
The tensor-power trace argument in LIMITS.md is a paper proof.
"""
from fractions import Fraction as Fr
from itertools import product
from collections import Counter


def sign(x,b):
    return 1-2*(x>>b&1)


def raw(i):
    # A single query pair has two possible decoders. Record 1 also
    # has a nonuniform mask, hence nonzero distance from the reference.
    weights=(2,2,2,2) if i==0 else (3,2,2,1)
    return {(q,q^(1<<i),noise):Fr(k*h,128)
            for q,k in enumerate(weights) for noise,h in [(0,15),(3,1)]}


def marginal(mu,side):
    law=Counter()
    for edge,w in mu.items():law[edge[side]]+=w
    return law


def thin(mu,side,ref):
    m=marginal(mu,side)
    return {t:w*min(1,ref[t[side]]/m[t[side]]) for t,w in mu.items()}


def answer(q,db):
    return (db[0] if q&1 else 0)^(db[1] if q&2 else 0)


def main():
    pi=[marginal(raw(0),d) for d in range(2)]
    assert all(value==Fr(1,4) for side in pi for value in side.values())
    eta=[(marginal(raw(1),d)-pi[d]).total() for d in range(2)]
    gamma=1-2*Fr(1,16)-sum(eta)
    assert eta==[Fr(1,8)]*2 and gamma==Fr(5,8)
    for i in range(2):
        mu=raw(i)
        nu=thin(thin(mu,0,pi[0]),1,pi[1])
        assert all(marginal(nu,d)<=pi[d] for d in range(2))
        assert sum(nu.values())>=1-sum(eta)
        def test(bit):
            matrix=Counter()
            for (l,r,noise),mass in nu.items():
                for a,b in product(range(4),repeat=2):
                    matrix[(l,a),(r,b)]+=4*mass*sign(a^b^noise,bit)
            first=[]; second=[]
            for db in product(range(4),repeat=2):
                assert sum(w for (l,r,h),w in mu.items()
                           if answer(l,db)^answer(r,db)^h!=db[i])==Fr(1,16)
                u={(q,answer(q,db)):Fr(1,2) for q in range(4)}
                v=dict(u)
                Mv=Counter(); Mtu=Counter()
                for (a,b),value in matrix.items():
                    Mv[a]+=value*v.get(b,0)
                    Mtu[b]+=value*u.get(a,0)
                x=sign(db[i],bit)*sum(w*Mv[k] for k,w in u.items())
                y=sum(w*w for r in [Mv,Mtu] for w in r.values())/2
                assert x>=gamma and y<=4
                first.append(x); second.append(y)
            return min(first),max(second)
        for bit in [0,1]:
            x,y=test(bit)
            print('record,bit / mass / min signed mean / max second moment',i,bit,sum(nu.values()),x,y)


if __name__=="__main__":main()
