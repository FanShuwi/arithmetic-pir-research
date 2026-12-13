"""Exact binary lifts for many stripes with common erroneous rows. Pure Python."""
from functools import lru_cache
from itertools import combinations, product
from collections import Counter


def subsets(s, k):
    for j in range(k+1):
        for x in combinations(range(s),j):
            yield sum(1<<r for r in x)


def xor_masks(x, vectors):
    v = 0
    while x:
        a = x & -x
        v ^= vectors[a.bit_length()-1]
        x ^= a
    return v


def anf(values):
    out = list(values)
    for i in range((len(values)-1).bit_length()):
        mask = 1<<i
        for j in range(len(values)):
            if j & mask:
                out[j] ^= out[j ^ mask]
    return out


def toggle(poly, term):
    if term in poly:
        poly.remove(term)
    else:
        poly.add(term)


def multiply(left,right):
    out = set()
    for p in left:
        for q in right:
            toggle(out,p | q)
    return out


def run(columns,b,t,D):
    c,s = len(columns),max(columns).bit_length()
    E = [xor_masks(x,columns) for x in range(1<<c)]
    d = min(x.bit_count() for x in E[1:])
    assert 2*t < d and D <= c*b
    # Substitute the exact single-stripe decoder, extended by zero elsewhere.
    table = [0]*(1<<s)
    valid = set()
    for z in E:
        for err in subsets(s,t):
            a = z ^ err
            assert a not in valid
            table[a]=err
            valid.add(a)
    coeff = anf(table)
    assert anf(coeff)==table
    costs = [a.bit_count() for a,v in enumerate(coeff) if v]
    assert max(costs,default=0)<=s-c
    markers = [set(a for a,v in enumerate(coeff) if v>>r&1)
               for r in range(s)]
    rows = [sum(((v>>r)&1)<<j for j,v in enumerate(columns))
            for r in range(s)]
    cap = (D+d-t-1)//(d-t)
    branch = Counter()

    @lru_cache(None)
    def represent(exclude,i):
        assert exclude.bit_count() < d
        ans = {0:0}
        for r,v in enumerate(rows):
            if exclude>>r&1:
                continue
            for x,q in list(ans.items()):
                ans.setdefault(x ^ v,q | (1<<r))
            if 1<<i in ans:
                return ans[1<<i]
        raise AssertionError("punctured matrix lacks rank")

    # Construct a polynomial with vector coefficients for all basis monomials.
    patterns = list(subsets(b*c,D))
    poly = {}
    @lru_cache(None)
    def extend(term,J,used):
        if not term:
            branch[J.bit_count()] += 1
            return frozenset((0,))
        remainder = term & (term-1)
        j = (term ^ remainder).bit_length()-1
        a,i = divmod(j,c)
        excluded = J | sum(1<<r for r in range(s) if used[r]>=cap)
        R = represent(excluded,i)
        out = set()
        for r in range(s):
            if R>>r & 1:
                counts = list(used)
                counts[r]+=1
                bit = 1<<(a*s+r)
                for item in extend(remainder,J,tuple(counts)):
                    toggle(out,item|bit)
                if J.bit_count()<t:
                    sub = extend(remainder,J|(1<<r),used)
                    m = {p<<(a*s) for p in markers[r]}
                    out ^= multiply(m,sub)
        return frozenset(out)

    for k,term in enumerate(patterns):
        items = extend(term,0,(0,)*s)
        for item in items:
            poly[item]=poly.get(item,0) ^ (1<<k)
    batch = min(D,t,b)
    degree = max(x.bit_count() for x in poly)
    rowdeg = max((x & sum(1<<(s*j+r) for j in range(b))).bit_count()
                 for r in range(s) for x in poly)
    assert degree<=D+batch*(s-c-1)
    assert rowdeg<=cap+batch
    # Make one simultaneous truth table if small. Otherwise directly accumulate.
    if s*b<=21:
        evaltable = [0]*(1<<(s*b))
        for x,w in poly.items():
            evaltable[x]=w
        evaltable=anf(evaltable)
        evaluate = evaltable.__getitem__
    else:
        def evaluate(z):
            val = 0
            for f,v in poly.items():
                if z&f==f:
                    val ^= v
            return val
    ncheck = 0
    for msg in range(1<<(b*c)):
        enc = sum(E[(msg>>(a*c)) & ((1<<c)-1)]<<(a*s) for a in range(b))
        want = sum(1<<i for i,term in enumerate(patterns) if term & msg == term)
        for supp in subsets(s,t):
            support = [r for r in range(s) if supp>>r&1]
            for errs in product(range(1,1<<b),repeat=len(support)):
                error = sum(((v>>a)&1)<<(a*s+r)
                            for r,v in zip(support,errs) for a in range(b))
                assert evaluate(enc^error) == want
                ncheck += len(patterns)
    print("code",columns,"[s,c,d]",(s,c,d),"b,t,D",(b,t,D),
          "marker deg",max(costs,default=0))
    print("bounds total,row",(D+batch*(s-c-1),cap+batch),
          "observed",(degree,rowdeg),"monomials",len(poly))
    print("distinct terminal marker counts",sorted(branch.items()),
          "basis checks",ncheck)
    return ncheck


if __name__ == '__main__':
    cases = [
        ((0b1010101,0b1100110,0b1111000),3,1,5),
        ((0b11111,),4,2,4),
        ((0b1111111,),3,3,3),
        ((0b11111100,0b11001111),2,1,3),
        ((0b111111,),3,0,3)
    ]
    print("total checks",sum(run(*args) for args in cases))
