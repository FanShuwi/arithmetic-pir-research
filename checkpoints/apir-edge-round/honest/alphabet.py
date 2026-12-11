"""A four-record, F5-as-five-symbols replay of the previous F3 truth-table design."""
from itertools import product
from collections import Counter

labels=list(product(range(2),repeat=2))

def counts(seed):
    return (seed.bit_count(), *(sum((seed>>j)&1 for j,z in enumerate(labels) if z[p]==v)
                                for p in range(2) for v in range(2)))

def layer(q,x):
    e=q[0]%3
    v=[0]*5
    for (a,b),c in zip(labels,x):
        z=2*e-q[1+a]-q[3+b]
        v[0]+=c*(e-2*z)
        v[1+a]+=c*z
        v[3+b]+=c*z
    return tuple(t%3 for t in v)

def encode(q,x):
    trits=layer(q,[t%3 for t in x])+layer(q,[t//3 for t in x])
    a=sum(t*3**j for j,t in enumerate(trits))
    return tuple(a//5**j%5 for j in range(7))

def read(resp,i):
    a=sum(t*5**j for j,t in enumerate(resp))
    def trit(j): return a//3**j%3
    return tuple((trit(j)+trit(j+1+i[0])+trit(j+3+i[1]))%3 for j in (0,5))

def main():
    assert 5**6<3**10<=5**7
    ref=Counter(map(counts,range(16)))
    rows=0
    for x in product(range(5),repeat=4):
        messages={q:encode(q,x) for q in ref}
        for i,target in enumerate(labels):
            assert Counter(counts(s^(1<<i)) for s in range(16))==ref
            for s in range(16):
                l,r=counts(s),counts(s^(1<<i))
                sign=1-2*((s>>i)&1)
                trits=[(sign*(b-a))%3 for a,b in zip(read(messages[l],target),read(messages[r],target))]
                assert trits[0]+3*trits[1]==x[i]
                rows+=1
    print('Native alphabet F5 with unrestricted symbol coding, 5^4 databases, 4 targets, all 16 integer-count seeds:',rows,'restored. Both old physical address marginals match. Each reply is 7 five-symbols for 10 trits.')
if __name__=='__main__': main()
