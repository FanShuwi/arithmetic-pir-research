"""Exact first unary lowering, F_3 power basis, lex-first irreducible and lex repetition code."""
import itertools
import json
from sympy.polys import galoistools as gf
from sympy.polys.domains import ZZ

class Field:
    def __init__(self, m):
        self.m = m
        for i, coeff in enumerate(itertools.product(range(3), repeat=m-1)):
            low = (1,) + coeff
            if gf.gf_irreducible_p([1] + list(reversed(low)),3,ZZ):
                self.modulus = low + (1,)
                self.trials = i+1
                break
        self.word_bits = (4*m).bit_length()
        self.mask = (1<<self.word_bits)-1
        self.tap = [(j,c) for j,c in enumerate(low) if c]
        self.theta = 1<<self.word_bits

    def pack(self, vec):
        return sum(int(c%3) << (self.word_bits*i) for i,c in enumerate(vec))

    def unpack(self, val):
        return [(val>>(self.word_bits*i)) & self.mask for i in range(self.m)]

    def add(self, a, b):
        return self.pack([x+y for x,y in zip(self.unpack(a),self.unpack(b))])

    def neg(self, a):
        return self.pack([-x for x in self.unpack(a)])

    def mul(self, a, b):
        t = a*b
        arr = [((t>>(self.word_bits*i)) & self.mask)%3 for i in range(2*self.m-1)]
        for l in reversed(range(self.m,len(arr))):
            if arr[l]:
                v=arr[l]
                for j,c in self.tap:
                    h=l-self.m+j
                    arr[h]=(arr[h]-c*v)%3
        return self.pack(arr[:self.m])

    def power(self, a, e):
        r=1
        while e:
            if e&1:r=self.mul(r,a)
            a=self.mul(a,a)
            e>>=1
        return r

    def inv(self,a):
        assert a
        return self.power(a,3**self.m-2)

    def proj(self,a):
        return a & self.mask

def unary(h, F, x):
    H=2*h-1
    vals=[]
    for _ in range(H):
        vals.append(x)
        x=F.power(x,3)
    cardinal=[[F.add(1,F.neg(F.power(F.add(y,-a%3),2))) for a in range(3)] for y in vals]
    ysum=0
    for pattern in itertools.product(range(3),repeat=H):
        label=next((a for a in (1,2) if pattern.count(a)>=h),0)
        if label:
            value=label
            for j,a in enumerate(pattern):
                value=F.mul(value,cardinal[j][a])
            ysum=F.add(ysum,value)
    for _ in range(16*h+4-H):
        ysum=F.power(ysum,3)
    return F.proj(ysum)

def main():
    m,h=48,2
    F=Field(m)
    X=F.theta
    w=F.pack([1]*m)
    order=3**m-1
    assert F.power(X,order)==1
    assert all(unary(h,F,c)==c for c in range(3))
    print('m',m,'h',h,'irreducibles tested through first',F.trials,'low/coefficient pairs',[(j,c) for j,c in enumerate(F.modulus) if c])
    print('pinned unary code active positions',list(range(16*h+4-(2*h-1),16*h+4)))
    pair_table = [(1,), (1,0,1), (1,1,0,0,1)]
    witnesses=0
    for coeff in pair_table:
        a=F.pack(coeff)
        rotated=F.mul(X,a)
        assert F.unpack(a)[-1]==0 and F.unpack(rotated)==[0]+F.unpack(a)[:-1]
        x=F.mul(w,F.inv(a)); y=F.mul(w,F.inv(rotated))
        assert F.mul(x,a)==w and F.mul(y,rotated)==w
        for c in (0,1):
            left=unary(h,F,F.add(c,F.neg(x))); right=unary(h,F,F.add(c,F.neg(y)))
            print('pair deficits',coeff,'c',c,'values',left,right)
            witnesses+=left!=right
    assert witnesses
    print('distinct evaluated ordered pairs',witnesses)
    for c, records in [(1,[(0,1)]),(0,[(0,1),(0,2),(1,1)])]:
        y0=len(records)%3
        yA=sum(a==0 for a,_ in records)%3; yB=sum(b==0 for _,b in records)%3
        assert y0==c and (2*y0-yA-yB)%3==1
        print('repeated honest block pairs', records,'three real lookups',(y0,yA,yB))
if __name__=='__main__': main()
