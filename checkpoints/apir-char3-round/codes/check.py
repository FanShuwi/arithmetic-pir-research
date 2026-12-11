"""Independent exact checks for the ternary formal construction; standard Python."""
from collections import defaultdict
from itertools import combinations, product
from math import comb


def wt(n):
    result = 0
    while n:
        n, digit = divmod(n, 3)
        result += digit
    return result


def eliminate(rows, n):
    basis = {}
    for row in rows:
        row = [v % 3 for v in row]
        for j in sorted(basis):
            if row[j]:
                c = row[j]
                row = [(x-c*y) % 3 for x, y in zip(row, basis[j])]
        j = next((k for k in range(n) if row[k]), None)
        if j is None:
            if row[-1]:
                return None
            continue
        inv = row[j]
        basis[j] = [(inv * x) % 3 for x in row]
    sol = [0]*n
    for j in sorted(basis, reverse=True):
        sol[j] = (basis[j][-1] - sum(basis[j][k]*sol[k] for k in range(j+1,n))) % 3
    return sol


def check_words():
    D, h = 3, 2
    for m in (1, 2, 3, 4):
        letters = [0]+[3**i for i in range(m)]
        words = [w for w in product(letters, repeat=D) if w.count(0)<h]
        rows = [[1]*len(words)+[1]]
        for pattern in product(letters, repeat=D):
            if 0 < wt(sum(pattern)) < h:
                rows.append([int(all(not a or a==b for a,b in zip(pattern,w))) for w in words]+[0])
        sol = eliminate(rows, len(words))
        if sol is not None:
            assert all(sum(a*b for a,b in zip(row,sol))%3 == row[-1] for row in rows)
            print("word system", "D",D,"h",h,"m",m,"unknowns",len(words),"equations",len(rows),
                  "nonzero weights",sum(bool(x) for x in sol))
            return [(w,c) for w,c in zip(words,sol) if c],m
    raise AssertionError("no word system")


def small_polynomial():
    # Reduced polynomial of the majority of a ternary constant repetition word.
    # Off the radius-one balls choose zero. Substitute X_i=Z^(3^i).
    p = defaultdict(int)
    for v in product(range(3), repeat=3):
        majority = next((a for a in range(3) if v.count(a)>=2), 0)
        if not majority:
            continue
        # indicator 1-(x-v)^2
        for powers in product(range(3), repeat=3):
            c = majority
            for a,j in zip(v,powers):
                c *= (1-a*a,2*a,-1)[j]
            p[sum(d*3**i for i,d in enumerate(powers))] += c
    p = {j:c%3 for j,c in p.items() if c%3}
    deriv = {}
    for b in range(3):
        coeffs = [sum(c*comb(j,r)*b**(j-r) for j,c in p.items() if j>=r)%3 for r in range(27)]
        assert coeffs[0]==b
        assert all(not c or wt(r)>=2 for r,c in enumerate(coeffs) if r)
        deriv[b]=coeffs
    return p,deriv


def row_check(W, m, p):
    # The ternary power-word lifts the three-row gap from the one-row code.
    H = defaultdict(int)
    for word,c in W:
        blank = next((i for i,w in enumerate(word) if not w),None)
        for j,a in (p.items() if blank is not None else [(0,1)]):
            terms = [w*27 for w in word]
            if blank is not None:
                terms[blank]=j
            H[tuple(terms)]+=a*c
    H={g:v%3 for g,v in H.items() if v%3}
    # enumerate surviving Lucas digit choices rather than zero binomials
    def choices(j):
        if not j: return [(0,1)]
        k,v=divmod(j,3)
        return [(3*t+e,c*comb(v,e)%3) for t,c in choices(k) for e in range(v+1)]
    checks=0
    for b in product(range(3),repeat=3):
        acc=defaultdict(int)
        for g,c in H.items():
            for picks in product(*(choices(j) for j in g)):
                beta=tuple(i for i,_ in picks)
                if wt(sum(beta))>=2: continue
                term=c
                for v,j,(e,u) in zip(b,g,picks):
                    term=term*u*pow(v,j-e,3)%3
                acc[beta]+=term
        assert acc.pop((0,0,0),0)%3==b[0]*b[1]*b[2]%3
        assert not any(v%3 for v in acc.values())
        checks+=1
    print("three-row formal expansions","terms",len(H),"centers",checks)


# Exact F_27 in power basis, modulus X^3+2X+1, which has no root in F_3.
def digits(a):
    return (a%3,a//3%3,a//9)
def pack(v):
    return sum((a%3)*3**i for i,a in enumerate(v))
def add(a,b):
    return pack([x+y for x,y in zip(digits(a),digits(b))])
def mul(a,b):
    v=[0]*5
    for i,x in enumerate(digits(a)):
        for j,y in enumerate(digits(b)):
            v[i+j]+=x*y
    for j in (4,3):
        v[j-3]-=v[j]
        v[j-2]-=2*v[j]
    return pack(v[:3])
M=[[mul(a,b) for b in range(27)] for a in range(27)]
A=[[add(a,b) for b in range(27)] for a in range(27)]
P=[[1] for _ in range(27)]
for a in range(27):
    for _ in range(26):
        P[a].append(M[a][P[a][-1]])
assert all(P[a][26]==1 for a in range(1,27))


def check_lower(deriv):
    H = {}
    for alpha,b,zeta in product(range(27),range(3),range(27)):
        v=b
        for j,c in enumerate(deriv[b]):
            if j and c:
                mon=M[P[alpha][26-j]][P[zeta][j]]
                v=A[v][M[mon][c*pow(2,j,3)%3]]
        H[alpha,b,zeta]=v%3
    count=0
    for mask in product(range(2),repeat=6):
        alpha=pack([2-mask[2*i]-mask[2*i+1] for i in range(3)])
        goal=int(all(mask))
        for b,zeta,delta in product(range(3),range(27),(1,2)):
            shifted=H[alpha,(b+delta)%3,A[zeta][M[delta][alpha]]]
            assert (shifted-H[alpha,b,zeta])%3==delta*goal%3
            count+=1
    print("signed ternary design increments","bits=6",count,
          "nonconstant exponent digit-weight",min(wt(r) for cs in deriv.values() for r,c in enumerate(cs) if r and c))


def check_signed_slots():
    for T in range(1,5):
        q=3**T
        size=1<<(q-1).bit_length()
        addresses=list(product(range(3),repeat=T))
        for v in product(range(2),repeat=T):
            if not any(v): continue
            seen=set()
            perm={}
            for x in addresses:
                if x in seen: continue
                orbit=[tuple((e+j*d)%3 for e,d in zip(x,v)) for j in range(3)]
                seen.update(orbit)
                ring=[]
                for cell in orbit:
                    i=addresses.index(cell)
                    ring.append([i]+([q+i] if q+i<size else []))
                d=max(map(len,ring)); slots=sum(ring,[])
                for j,s in enumerate(slots):
                    s1=slots[(j+d)%len(slots)]
                    a,b=addresses[s%q],addresses[s1%q]
                    assert any(b==tuple((t+sgn*e)%3 for t,e in zip(a,v)) for sgn in (1,2))
                    perm[s]=s1
            assert sorted(perm.values())==list(range(size))
    print("complete-vector slot permutations T=1..4, all nonzero Boolean shifts",sum(2**t-1 for t in range(1,5)))


if __name__=='__main__':
    W,m=check_words()
    p,deriv=small_polynomial()
    row_check(W,m,p)
    check_lower(deriv)
    check_signed_slots()
