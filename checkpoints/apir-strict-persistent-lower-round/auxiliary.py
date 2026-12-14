"""Check GATES examples and the exact SLOPES threshold over binary fields."""
from itertools import product
from random import Random

def independent(rows):
    basis={}
    for v in rows:
        while v:
            j=v.bit_length()-1
            if j not in basis:
                basis[j]=v
                break
            v^=basis[j]
    return basis

def gate():
    # True systems where first variation has full coordinate span.
    for r in range(2,11):
        def splits(a,b):
            if b==a+1:return [1<<a]
            c=(a+b)//2
            return splits(a,c)+splits(c,b)+[((1<<b)-(1<<a))]
        supports=splits(0,r)[:-1]
        masks=[((1<<r)-1)^u for u in supports]
        rows=[sum(int((z&m)==m)<<j for j,m in enumerate(masks)) for z in range(1<<r)]
        assert len(independent(rows))==2*r-2
    print("tree full-span tests: 9")

def active():
    # Nodes with q-independent test inputs are NOT required to be reachable.
    # Evaluate all derivatives as formal polynomials in q at 0 (mod 101).
    rng=Random(8911)
    prime=101
    def trim(a):
        while a and not a[-1]: a.pop()
        return a
    def mul(a,b):
        c=[0]*(len(a)+len(b))
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                c[i+j]=(c[i+j]+x*y)%prime
        return trim(c)
    checked=0
    for _ in range(3000):
        n=rng.randrange(1,8)
        vals=[[0,1],[1]]+[[] for _ in range(n)]
        edges=[[] for _ in vals]
        ops=["q","one"]+["in"]*n
        for k in range(24):
            i,j=rng.choices(range(len(vals)),k=2)
            op=rng.choice(["+","-","*","*"])
            x,y=vals[i],vals[j]
            if op=="*":
                value=mul(x,y)
                parents=([i] if y else [])+([j] if x else [])
            else:
                c=1 if op=="+" else -1
                value=trim([((x[l] if l<len(x) else 0)+c*(y[l] if l<len(y) else 0))%prime
                             for l in range(max(len(x),len(y)))])
                parents=[i,j]
            parents=[a for a in parents if a>=2 and (a<2+n or edges[a])]
            vals.append(value)
            edges.append(parents)
            ops.append(op)
        outs=rng.choices(range(2+n,len(vals)),k=rng.randrange(1,6))
        outs=[j for j in outs if edges[j]]
        take=set(outs)
        for j in reversed(range(len(vals))):
            if j in take:take.update(edges[j])
        ns=sum(ops[i]=="in" for i in take)
        count=sum(ops[i] in ("+","-") for i in take)
        assert count>=ns-len(outs)
        excess=sum(len(edges[i]) for i in take)+len(outs)-len(take)
        assert sum(len(edges[i])==2 for i in take)==ns-len(outs)+excess
        live={i for i in take if vals[i]}
        sources=[i for i in live if not any(j in live for j in edges[i])]
        assert all(ops[j] in ("+","-") and len(edges[j])==1 for j in sources)
        assert sum(ops[i]=="*" and len(edges[i])==2 for i in take)<=len(sources)+excess
        if ns>0: checked+=1
    print("nonempty active DAGs checked:",checked)

def slopes():
    yes=no=0
    def is_representable(p,q,Z,B):
        # Column indices assigned only to the actually allowed characters.
        masks=[[(s,j) for j,s in enumerate(s for s in range(1<<q) if s.bit_count()<b)] for b in B]
        offsets=[]
        cols=0
        for bank in masks:
            offsets.append(cols)
            cols += len(bank)<<(p*q)
        basis={}
        for y in range(1<<q):
            prodz=[sum((y if z>>i&1 else 0)<<(i*q) for i in range(p)) for z in Z]
            for a in range(1<<(p*q)):
                v=0
                for bank,offset,sh in zip(masks,offsets,prodz):
                    ptr=offset+(a^sh)*len(bank)
                    for s,j in bank:
                        if s&~y==0: v ^= 1<<(ptr+j+1)
                v |= int(y==(1<<q)-1)
                while v>1:
                    j=v.bit_length()-1
                    if j not in basis:
                        basis[j]=v
                        break
                    v ^= basis[j]
                if v==1:return False
        return True
    for p,Z,banks,maxq in [(1,[0,1],list(product((1,2,3),repeat=2)),5),
                            (2,[1,2,3],[(1,1,1),(1,2,1),(2,1,2)],4),
                            (2,[0,1,2,3],[(1,1,1,1)],4)]:
        for B in banks:
            for q in range(1,maxq+1):
                solvable=is_representable(p,q,Z,B)
                assert solvable==(q<sum(B)),(p,q,Z,B)
                if solvable: yes+=1
                else: no+=1
    print("honest address systems, representable:",yes,"annihilator:",no)

if __name__=="__main__":
    gate()
    active()
    slopes()
