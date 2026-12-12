"""Exact terminal test. Small tables intentionally exercise H >= p, S empty,
degree-zero pads, node zero, multiple occurrences, arbitrary native records, and
a whole two-server graph. Standard library. Run with -B and assertions.
"""
from collections import Counter
from itertools import product
from functools import reduce, lru_cache
from math import comb
from check import K


class Series:
    def __init__(self, field, nodes):
        self.f=field
        self.m=m=len(nodes)
        assert len(set(nodes))==m
        self.z=nodes
        self.P=[[field.power(z,j) for j in range(m)] for z in nodes]
        self.V=field.inverse(self.P)
        self.single=(1,)+(0,)*(m-1)

    def mul(self,a,b):
        f=self.f
        return tuple(f.add(*(f.mul(a[i],b[j-i]) for i in range(j+1)))
                     for j in range(self.m))

    @lru_cache(None)
    def interpolate(self,table):
        f=self.f
        y=f.matvec(self.V,table)
        assert f.matvec(self.P,y)==list(table)
        return y

    @lru_cache(None)
    def shares(self,y):
        f=self.f
        return tuple(f.add(*(f.mul(a,row[j]) for a,row in zip(y,self.P)))
                     for j in range(self.m))

    def left(self,index,tables,values):
        f=self.f
        H=len(tables)
        row=self.single
        den=(1,f.neg(self.z[index]))[:self.m]+(0,)*max(0,self.m-2)
        for j,t in enumerate(tables):
            row=self.mul(row,self.shares(t))
            if j:row=self.mul(row,den)
        return f.add(*(f.mul(x,y) for x,y in zip(row,self.interpolate(values))))

    def right(self,x,pads,values):
        # Build coefficients of the right polynomial by expanding the actual
        # nonempty pad sets. This endpoint does not have 'index'.
        f=self.f
        H=len(x); ans=[0]*H
        vf=self.interpolate(values)
        for i in range(1,1<<H):
            if any(not x[j] and not (i>>j&1) for j in range(H)):
                continue
            a=self.single
            for j,t in enumerate(pads):
                if i>>j&1:a=self.mul(a,self.shares(t))
            for b in range(i.bit_count()):
                q=f.add(*(f.mul(h,g) for h,g in zip(a,vf[b:])))
                ans[b]=f.add(ans[b],f.mul(q,(-1)**b*comb(i.bit_count()-1,b)%f.p))
        return ans

    def eval(self,right,z):
        f=self.f
        return reduce(lambda acc,a:f.add(a,f.mul(z,acc)),right[::-1],0)


def test_local(p,modulus,M,H):
    f=K(p,modulus)
    f.verify()
    nodes=tuple(range(M))
    s=Series(f,nodes)
    # A non-prime-field-valued recipe and repeated raw labels.
    vals=tuple((p+1+x*x+2*x)%f.size for x in range(M))
    names=[(h*h+2*h)%2 for h in range(H)]
    count=0
    for bits in product(range(2),repeat=2):
        x=[bits[j] for j in names]
        for trial in range(6):
            base=[tuple((trial+(k+1)*j+j*j)%p for j in range(M)) for k in range(2)]
            pads=[base[h] for h in names]
            right=s.right(x,pads,vals)
            for i,z in enumerate(nodes):
                shifted=[tuple((t+(i==k)*xx)%p for k,t in enumerate(pad)) for xx,pad in zip(x,pads)]
                left=s.left(i,shifted,vals)
                assert f.add(left,f.neg(s.eval(right,z)))==vals[i]*int(all(x))
                count+=1
    print('p M H local values checked',p,M,H,count)


def test_graph():
    # Two physical index bits, independent fair alpha, u=i xor alpha.
    # X0=alpha bit0, X1=alpha bit1.  Four terms interpolate the exact
    # multilinear extension of X -> database[u xor X]. Pad the products
    # with repeated occurrences to a common H=3 over GF(2^11).
    f=K(2,[1,0,1]+[0]*8)
    f.verify()
    s=Series(f,(0,1,2,3))
    patterns=[(0,0,0),(1,1,1),(0,1,0)]
    database=(17,50,101,512)
    tables=[tuple(database[i]^database[i^1] for i in range(4)),
            tuple(database[i]^database[i^2] for i in range(4)),
            (reduce(int.__xor__,database),)*4]

    # role + public bits + eight prime pad bits.  g is X, and
    # f.pack uses precisely that basis. Check actual Moore decoding.
    g=2
    W=[[f.power(g,j*2**i) for j in range(11)] for i in range(11)]
    inv=f.inverse(W)
    def spell(role,z,pads):
        return g,f.pack([role,z&1,z>>1]+list(pads))
    def answer(msg):
        assert msg[0]==g
        bits=f.matvec(inv,[f.power(msg[1],2**i) for i in range(11)])
        assert all(x in (0,1) for x in bits)
        role=bits[0]; z=bits[1]+2*bits[2]
        assert spell(role,z,bits[3:])==msg
        pads=tuple(tuple(bits[3+4*k:7+4*k]) for k in range(2))
        if not role:
            return (database[z]^reduce(int.__xor__,
                    (s.left(z,[pads[j] for j in pat],f0)
                    for f0,pat in zip(tables,patterns))),0,0)
        a=[0]*3
        for f0,pat in zip(tables,patterns):
            c=s.right([z>>j&1 for j in pat],[pads[j] for j in pat],f0)
            a=[x^y for x,y in zip(a,c)]
        return tuple(a)
    raw=list(product(range(4),product(range(2),repeat=8)))
    replies={spell(role,z,pad):answer(spell(role,z,pad))
             for z,pad in raw for role in range(2)}
    assert len(replies)==2048
    marg=[]; edges=0
    for i in range(4):
        L,R=Counter(),Counter()
        for alpha,pad in raw:
            u=i^alpha
            left=spell(0,u,[v^((u==j%4)*(alpha>>(j//4)&1)) for j,v in enumerate(pad)])
            right=spell(1,alpha,pad)
            L[left]+=1;R[right]+=1
            assert replies[left][0]^s.eval(replies[right],s.z[u])==database[i]
            edges+=1
        marg.append((L,R))
    assert all(t==marg[0] for t in marg)
    print('GF(2^11) fixed g, both queries Moore-decoded. edges / names / role marginals',
          edges,len(replies),[len(a) for a in marg[0]])


if __name__=='__main__':
    assert __debug__
    test_local(2,[1,1],1,1)
    test_local(2,[1,1,0],8,5)
    test_local(3,[1,0],9,4)
    test_local(5,[2,0],8,7)
    test_graph()
