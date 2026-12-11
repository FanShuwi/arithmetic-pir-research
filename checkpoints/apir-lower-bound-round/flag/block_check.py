"""Exact small checks of the public-flag restriction on genuine private queries."""
from fractions import Fraction
from itertools import product

def space(rows):
    v = {0}
    for r in rows:
        v |= {x ^ r for x in v}
    return frozenset(v)

def dot(a,b):
    return (a & b).bit_count() & 1

def key(a,rows,k):
    return sum(dot(a,row)<<h for h,row in enumerate(rows[:k]))

def cap(s,t,flag):
    r = len(s).bit_length()-1
    k = max(r-t,0)
    cut = {w for w in s if key(w,flag,k)==0}
    return frozenset(cut if len(cut)<=1<<t else {0}), k

def main():
    # Four disjoint two-bit blocks, each returning its address-selected row.
    n, t = 8, 2
    banks = [space(x & (3 << j) for j in range(0,n,2)) for x in range(1<<n)]
    assert set.intersection(*[set(s) for s in banks]) == {0}
    # On this check t is small; the conditional-on-surjection identity
    # proved above works with any t, even without its uniform probability bound.
    targetset = (0,4)
    flag = (0b11101110,0b11001010,0b01001010,0)
    assert all(key(1<<i,flag,len(flag))==0 for i in targetset)
    cut = [cap(s,t,flag) for s in banks]
    hist, unequal, nforced = {}, 0, 0
    for i in range(n):
        assert {x ^ (1<<i) for x in range(1<<n)} == set(range(1<<n))
        for x in range(1<<n):
            y = x ^ (1<<i)
            u,v = banks[x],banks[y]
            assert any((a ^ (1<<i)) in v for a in u)
            a,ku = cut[x]; b,kv = cut[y]
            if i not in targetset:
                continue
            k = max(ku,kv)
            is_onto = len({key(w,flag,k) for w in u&v}) == 1<<k
            succeeds = any((u0^(1<<i)) in b for u0 in a)
            if is_onto:
                assert succeeds
                nforced += 1
                unequal += (ku!=kv)
            hist[is_onto,succeeds] = hist.get((is_onto,succeeds),0)+1
    assert unequal>0 and nforced>0 and any((not z[1]) for z in hist)
    print('true complete edge checks', n*(1<<n), 'private marginals',1<<n)
    print('two protected targets: onto/success counts',sorted(hist.items()))
    print('locally unequal prefix depths on guaranteed successes',unequal)
    # All four blocks move, the other three by their first-bit direction.
    # Every nonzero local row is indispensable for some genuine target.
    essential=0
    minimum=n
    for x in range(1<<n):
        needed=set()
        for i in range(n):
            parent=i//2
            shift=sum(1 << (2*j+(i%2 if j==parent else 0)) for j in range(4))
            y=x^shift
            u,v=banks[x],banks[y]
            assert u&v=={0}
            minimum=min(minimum,max(len(u),len(v)).bit_length()-1)
            lifts=[a for a in u if (a^(1<<i)) in v]
            assert lifts==[x&(3<<(2*parent))]
            needed.update(lifts)
        assert space(needed)==banks[x]
        essential+=len([b for b in range(4) if x&(3<<(2*b))])
    assert minimum==2
    print("all blocks shifted; global minimum innovation",minimum,
          "forced nonzero local rows across left sites",essential)
    # Exact barrier: protecting e0 forces h(u)=h(v) on u+v=e0.
    # All pairs of ambient hash-row coefficients on e1,e2 are sample points.
    nrows=3
    count=total=0
    for rows in product((0,2,4,6),repeat=nrows):
        total+=1
        count+= key(2,rows,nrows)==0
    assert Fraction(count,total)==Fraction(1,1<<nrows)
    print('zero common space, unique decomposition, probability',Fraction(count,total))

if __name__ == '__main__':
    main()
