"""Exact F4 GL and symplectic-domain couplings; no floating point/random seeds."""
from itertools import product
from collections import Counter
from fractions import Fraction
def add(x,y):return tuple(a^b for a,b in zip(x,y))
def mul(a,b):
    out=0
    while b:
        if b&1:out^=a
        a<<=1;b>>=1
        if a&4:a^=7
    return out
def scale(x,v):return tuple(mul(x,a) for a in v)
def po(a,u):return tuple(mul(x,y) for x in a for y in u)
def det(c):return mul(c[0],c[3])^mul(c[1],c[2])
def alt(c):return (0,c[1]^c[2],c[1]^c[2],0)
def inv(A):
    a,b,c,d=A;w=det(A)
    wi=next(t for t in range(4) if mul(w,t)==1)
    return scale(wi,(d,b,c,a))
def mv(a,v):
    return (mul(a[0],v[0])^mul(a[1],v[1]),mul(a[2],v[0])^mul(a[3],v[1]))
def verify(kind):
    U=list(product(range(4),repeat=2)); domain=[a for a in product(range(4),repeat=4)
        if det(a if kind=='GL' else alt(a))]
    H=len(domain);M=1<<(H-1).bit_length()
    ids={a:i for i,a in enumerate(domain)}
    m={a:1+(i<M-H) for i,a in enumerate(domain)}
    rules={}
    for u,alpha in product(U,repeat=2):
        direction=po(alpha,u);rule={}
        if any(direction):
            todo=set(domain)
            while todo:
                a=min(todo)
                line=sorted(b for j in range(4) if (b:=add(a,scale(j,direction))) in ids)
                assert len(line)>=3
                todo.difference_update(line)
                slots=[(j,k) for j in line for k in range(m[j])]
                d=max(m[j] for j in line)
                for s,slot in enumerate(slots):
                    out=slots[(s+d)%len(slots)]
                    assert slot[0]!=out[0]
                    lam=next(j for j in range(1,4) if add(slot[0],scale(j,direction))==out[0])
                    rule[slot]=out
                    if kind!='GL':
                        ac=inv(alt(slot[0]));ad=inv(alt(out[0]))
                        b=mv(ac,alpha);v=mv(ad,u)
                        assert add(ad,ac)==scale(lam,add(po(b,v),po(v,b)))
        else:
            rule={(a,j):(a,j) for a in domain for j in range(m[a])}
        assert len(set(rule.values()))==len(rule)==M
        rules[u,alpha]=rule
    expected=Counter({(u,a):m[a] for a in domain for u in U})
    for i in U:
        left=Counter();right=Counter()
        for alpha in U:
            u=add(i,alpha)
            for (a,j),(b,k) in rules[u,alpha].items():
                left[u,b]+=1;right[alpha,a]+=1
        assert left==right==expected
    print(kind,'m=2 over F4, support size, uniform slots, all target-seed pairs, equal full named marginals',H,M,len(U)**2*M)
def main():
    verify('GL')
    verify('alternating polar nonsingular')
if __name__=='__main__':main()
