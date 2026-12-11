"""Two-bit-address exact end-to-end example of the ternary lowering, on F_9."""
from itertools import product
from collections import Counter


def add(x,y):
    return (x%3+y%3)%3+3*((x//3+y//3)%3)

def scale(a,x):
    return (a*(x%3))%3 + 3*((a*(x//3))%3)

def seed_address(s):
    return tuple(s//3**j%3 for j in range(5))

def number(v):
    return sum(d*3**j for j,d in enumerate(v))

def increment(v,w,t):
    return tuple((x+t*y)%3 for x,y in zip(v,w))

def pair(s,i):
    a=seed_address(s%243)
    shift=(1,int(i[0]==0),int(i[0]==1),int(i[1]==0),int(i[1]==1))
    smallest=min(number(increment(a,shift,j)) for j in range(3))
    first=seed_address(smallest)
    groups=[]
    for j in range(3):
        n=number(increment(first,shift,j))
        groups.append([n]+([n+243] if n+243<256 else []))
    slots=sum(groups,[])
    other=slots[(slots.index(s)+max(map(len,groups)))%len(slots)]
    b=seed_address(other%243)
    sign=1 if b==increment(a,shift,1) else 2
    assert b==increment(a,shift,sign)
    return a,b,sign

def answer(address,X):
    # G=y_empty - (2 - lambda_{1} - lambda_{2}) zeta.
    ans=[0]*5
    y=address[0]
    for (z,t),x in zip(product(range(2),repeat=2),X):
        zeta=2*y-address[1+z]-address[3+t]
        for j,c in [(0, y-2*zeta),(1+z,zeta),(3+t,zeta)]:
            ans[j]=add(ans[j],scale(c,x))
    return ans

def projection(ans,i):
    return add(ans[0],add(ans[1+i[0]],ans[3+i[1]]))

dbs=[tuple(3*(z==j) for z in range(4)) for j in range(4)] + [(2,3,7,8)]
reference=Counter(seed_address(s%243) for s in range(256))
count=0
for i in product(range(2),repeat=2):
    marg=[Counter(),Counter()]
    for s in range(256):
        a,b,sgn=pair(s,i)
        marg[0][a]+=1
        marg[1][b]+=1
        for db in dbs:
            av,bv=projection(answer(a,db),i),projection(answer(b,db),i)
            out=scale(sgn,add(bv,scale(-1,av)))
            assert out==db[2*i[0]+i[1]]
            count+=1
    assert marg[0]==marg[1]==reference
print("F9 native signed recovery: 4 targets, all 256 honest seeds, 5 databases,",count,
      "decodes; both full marginals identical at every target; four lengths 10,10,5,5")
