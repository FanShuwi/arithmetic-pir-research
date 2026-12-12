"""N=4, two singleton blocks, no early epoch. Full regular Fourier branches
on genuine opaque records. Includes raw integer pad spellings, Moore
packing, reply aggregation by S, projection, and the final Bezout identity.
Wrap/slot counts and unbounded-degree repair are tested separately.
"""
from functools import lru_cache
from itertools import product
from nodes import Quad, Series, K


def moore(F,g,bit_count):
    """D=2. The test oracle uses K.inverse to implement native inversion."""
    p=F.p
    w=p.bit_length()-1
    assert F.power(g,p)!=g and F.power(g,p*p)==g
    A=[[1,g],[1,F.power(g,p)]]
    B=F.inverse(A)
    @lru_cache(None)
    def pack(c):
        return F.add(c%(1<<w),F.mul(g,c>>w))
    @lru_cache(None)
    def unpack(y):
        a,b=F.matvec(B,[y,F.power(y,p)])
        # In the circuit these are equality tests against the prime digits.
        a=next(k for k in range(1<<w) if a==k)
        b=next(k for k in range(1<<w) if b==k)
        return a+(b<<w)
    def send(values):
        B=2*w
        bits=sum(u<<(j*bit_count) for j,u in enumerate(values))
        assert all(0<=u<1<<bit_count for u in values)
        payload=[g]+[pack((bits>>j)% (1<<B)) for j in range(0,len(values)*bit_count,B)]
        assert payload[0]==g
        back=sum(unpack(y)<<(B*j) for j,y in enumerate(payload[1:]))
        decoded=tuple((back>>(bit_count*j))%(1<<bit_count) for j in range(len(values)))
        assert decoded==tuple(values)
        return decoded
    return send


def branch(F,g,q):
    p=F.p
    power2=tuple(product(range(q),repeat=2))
    labels=lambda i:(i%q,i//q)
    subsets=[(0,),(1,),(0,1)]
    assignments={S:tuple(product(range(q),repeat=len(S))) for S in subsets}
    bases=[F.add(x,F.mul(g,y)) for y in range(p) for x in range(p)]
    assert len(set(bases))==p*p
    if p==2:
        A=Quad(F,g)
        points=[x+16*y for y in bases for x in bases]
        assert all(A.unit(x^y) for x in points for y in points if x!=y)
        coords=lambda u:(u%16,u//16)
        embed=lambda t:t[0]+16*t[1]
    else:
        A=F
        points=bases
        coords=lambda u:(u,)
        embed=lambda t:t[0]
    assert len(points)>=q*q
    tools={S:Series(A,tuple(points[:len(assignments[S])])) for S in subsets}
    entries=[]
    for T in power2:
        S=tuple(j for j in range(2) if T[j])
        if not S:continue
        for b in assignments[S]:
            word=tuple((k,T[k],v) for k,v in zip(S,b))
            entries.append((S,T,b,word))
    names=sorted({(S,z,letter) for S,_,_,word in entries
                    for z in assignments[S] for letter in word})
    def bit(alpha,letter):
        k,u,v=letter
        return int(alpha[k]*u%q==v)
    def character(exp):
        return ((1,-1) if q==2 else (1,0,-1))[exp%q]%p
    @lru_cache(None)
    def table(S,T,b,db):
        def component(z):
            return F.add(*(F.mul(x,character(sum(b)+sum(T[k]*(c-labels(i)[k])
                                  for k,c in zip(S,z)))) for i,x in enumerate(db)))
        return tuple(component(z) for z in assignments[S])
    send=moore(F,g,16)
    def left(message,db):
        u=message[:2]
        Y=dict(zip(names,message[2:]))
        out=F.add(*db)
        for S,T,b,word in entries:
            y=[tuple(Y[S,z,l]%p for z in assignments[S]) for l in word]
            idx=assignments[S].index(tuple(u[k] for k in S))
            value=tools[S].left(idx,y,table(S,T,b,db))
            out=F.add(out,coords(value)[0])
        return out
    def right(message,db):
        alpha=message[:2]
        beta=dict(zip(names,message[2:]))
        coef={S:[0,0] for S in subsets}
        for S,T,b,word in entries:
            pads=[tuple(beta[S,z,l]%p for z in assignments[S]) for l in word]
            vals=tools[S].right([bit(alpha,l) for l in word],pads,table(S,T,b,db))
            for l,v in enumerate(vals):
                coef[S][l]=A.add(coef[S][l],v)
        return {S:tuple(coords(x) for x in v) for S,v in coef.items()}
    def recover(u,L,R):
        for S,row in R.items():
            idx=assignments[S].index(tuple(u[k] for k in S))
            value=tools[S].eval(tuple(map(embed,row)),points[idx])
            L=F.add(L,F.neg(coords(value)[0]))
        return L
    @lru_cache(None)
    def test(i,db):
        vals=set()
        for alpha in power2:
            u=tuple((a-b)%q for a,b in zip(labels(i),alpha))
            for pattern in (0,1,2):
                beta=tuple((1,65534,1+((j*7841+479)%65534))[pattern]
                           for j in range(len(names)))
                Y=tuple(v+bit(alpha,l)*int(tuple(u[k] for k in S)==z)
                        for v,(S,z,l) in zip(beta,names))
                L=left(send(u+Y),db)
                R=right(send(alpha+beta),db)
                vals.add(recover(u,L,R))
        assert vals=={F.mul(q*q%p,db[i])}
        return vals.pop()
    return test


def main():
    for p,polynomial in ((2,[1,1,0,0]),(3,[1,0]),(5,[2,0])):
        F=K(p,polynomial)
        g=F.power(2,5) if p==2 else p
        binary=branch(F,g,2)
        ternary=branch(F,g,3)
        examples=[tuple(int(i==j) for j in range(4)) for i in range(4)]
        examples.append((1,p,p+1,F.size-1))
        for i,db in product(range(4),examples):
            y,z=binary(i,db),ternary(i,db)
            # 9 - 2 * 4 = 1. Both branches run in all fields.
            assert F.add(z,F.neg(y),F.neg(y))==db[i]
        print("p / field size / seed degree / targets x databases / regular branch tapes",
              p,F.size,2,4*len(examples),4*len(examples)*3*(4+9))


if __name__=="__main__":main()
