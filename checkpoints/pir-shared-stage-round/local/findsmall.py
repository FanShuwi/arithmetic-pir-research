"""Reconstruct the smallest certificate in an empty scratch directory."""
from itertools import product
from pathlib import Path

idx = {}
pivots = {}
labels = []


def col(w):
    value=0
    for j in (1,2):
        e=w[j]
        while e:
            a=list(w)
            a[0]|=e
            a[j]^=e
            value ^= 1 << idx.setdefault((j,tuple(a)),len(idx))
            e=(e-1)&w[j]
    return value


lead=(28,1,2)
target=col(lead)
sol=0
bits=int.bit_count
masks=sorted(range(1,32),key=bits)
for t in product([0]+masks,masks,masks):
    if bits(t[0])>=3 or (t[0]|t[1]|t[2])!=31 or sum(map(bits,t))>6:
        continue
    c=1<<len(labels)
    labels.append(t)
    a=col(t)
    while a:
        j=a.bit_length()
        if j not in pivots:
            pivots[j]=(a,c)
            break
        v,y=pivots[j]
        a,c=a^v,c^y
    while target and target.bit_length() in pivots:
        v,y=pivots[target.bit_length()]
        target,sol=target^v,sol^y
    if not target:
        break
assert target==0
print(f'p20.txt search: {len(labels)} candidates, {len(pivots)} pivots')
with Path('p20.txt').open('x',encoding='ascii') as f:
    for w in [lead]+[v for j,v in enumerate(labels) if sol>>j&1]:
        f.write(str(w[0]+32*w[1]+1024*w[2])+'\n')
