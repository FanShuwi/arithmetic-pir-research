"""Exhaustive small checks for the chosen derivative graph in ANCHORS."""
from random import Random
from itertools import product

def rank(w):
    piv={}
    for a in w:
        while a:
            j=a.bit_length()
            if j not in piv:
                piv[j]=a
                break
            a^=piv[j]
    return len(piv)

def evaluate(n,gates,x,q,drop=None):
    # (value, gradient in the ORIGINAL n variables)
    v=[(x>>i&1,1<<i) for i in range(n)]+[(q&1,0),(q>>1&1,0),(1,0)]
    if drop is None:drop={}
    for j,(op,i,l) in enumerate(gates):
        a,da=v[i]
        b,db=v[l]
        if op=="+":
            v.append((a^b,da^db))
        else:
            if j in drop:
                if drop[j]==0:
                    assert a==0
                    db=0
                else:
                    assert b==0
                    da=0
            v.append((a*b,(da*b)^(db*a)))
    return v

def circuit(rng,n,size):
    z=[]
    for j in range(size):
        i,k=rng.choices(range(n+3+j),k=2)
        z.append((rng.choice("+*"),i,k))
    return z

def run():
    rng=Random(661022)
    total=skips=selected=nonzero_skipped=0
    for n in range(2,7):
        for _ in range(100):
            gates=circuit(rng,n,15)
            # D = a random affine subspace. One nonzero linear constraint.
            mask=rng.randrange(1,1<<n)
            c=rng.randrange(2)
            points=[x for x in range(1<<n) if (x&mask).bit_count()%2==c]
            raw=[1<<i for i in range(n)]+[0]*3
            chosen={}
            rows=[mask]
            for j,(op,i,l) in enumerate(gates):
                if op=="+":
                    raw.append(raw[i]^raw[l])
                else:
                    raw.append(0)
                    for r,k in enumerate((i,l)):
                        if rank(rows+[raw[k]])>len(rows):
                            chosen[j]=r
                            rows.append(raw[k])
                            break
            for q in range(4):
                table={x:evaluate(n,gates,x,q) for x in points}
                valid=points[:]
                for j,(op,i,l) in enumerate(gates):
                    if op=="*":
                        if j in chosen:
                            k=(i,l)[chosen[j]]
                            old=len(valid)
                            valid=[x for x in valid if table[x][k][0]==0]
                            assert len(valid)*2==old
                            selected+=1
                        else:
                            skips+=1
                            assert all(len({table[x][k][0] for x in valid})==1 for k in (i,l))
                            nonzero_skipped+=table[valid[0]][n+3+j][0]
                        assert len({table[x][n+3+j][0] for x in valid})==1
                assert len(valid)==1<<(n-len(rows))
                for x in valid:
                    pruned=evaluate(n,gates,x,q,chosen)
                    assert pruned==table[x]
                    for a,(v,w) in enumerate(pruned):
                        assert rank(rows+[w^raw[a]])==len(rows)
                    total+=1
    print("anchor evaluations:",total,"chosen:",selected,"skipped:",skips,
          "nonzero products among skips:",nonzero_skipped)
    # The two products in each row have the same high terms. One product is
    # skipped, and that product can be nonzero at its anchor.
    count=0
    for n in (2,4):
        g=[]
        out=[]
        for j in range(0,n,2):
            ptr=n+3+len(g)
            # Xi+q1, Xj+q2, product, Xi Xj, sum
            g.extend([("+",j,n),("+",j+1,n+1),("*",ptr,ptr+1),("*",j,j+1),("+",ptr+2,ptr+3)])
            out.append(ptr+4)
        for q in range(4):
            rows=[evaluate(n,g,x,q) for x in range(1<<n)]
            for idx in out:
                assert len({v[idx][1] for v in rows})==1
            x=sum((q&1)<<j for j in range(0,n,2))
            x|=sum(1<<j for j in range(1,n,2))
            pr=evaluate(n,g,x,q,{5*j+2:0 for j in range(n//2)})
            assert pr==rows[x]
            if q&1:
                assert all(pr[idx-1][0]==1 for idx in out)
            count+=1
    print("affine answers with internal cancellations:",count)
    # Unrelated anchors in the two evaluations of one product lose the first bit derivative.
    n=2
    g=[("+",1,n),("*",0,5)]
    assert (evaluate(n,g,0,0)[-1][1]^evaluate(n,g,0,1)[-1][1])==1
    assert evaluate(n,g,0,0)[-1][1]==evaluate(n,g,2,1)[-1][1]==0
    print("distinct-anchor failure for a nonlinear response: verified")

if __name__=="__main__":
    run()
