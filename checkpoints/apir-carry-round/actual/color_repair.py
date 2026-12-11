"""Symbolic integer coefficient compilation and exhaustive boundary checks, no dependencies."""
from collections import Counter
from itertools import product

def subsets(s):
    t=s
    while True:
        yield t
        if t==0:
            return
        t=(t-1)&s

def compile_two(h):
    full=(1<<h)-1
    terms=Counter()
    for right_factors in range(1<<h):
        nr=right_factors.bit_count()
        sign=(-1)**(h-nr)
        use_left=2*nr<=h
        minority=right_factors if use_left else full^right_factors
        for a in subsets(minority):
            terms[1-int(use_left),a] += sign*(1 if use_left else (-1)**a.bit_count())
    return {entry:w for entry,w in terms.items() if w}

def one_cut_test(h):
    terms=compile_two(h)
    assert max(a.bit_count() for (_,a) in terms)==h//2
    for symbols in product(range(3),repeat=h):
        # 0 = non-target bit-0, 1 = non-target bit-1, 2 = target.
        value=0
        for (role,a),coefficient in terms.items():
            hit=all((s==2 if a>>g&1 else (s==1 or (role and s==2))) for g,s in enumerate(symbols))
            value+=coefficient*hit
        assert value==int(all(s==2 for s in symbols))
    print('single-cut h:',h,'integer coefficients by (role, subset-size):',
          sorted({(r,a.bit_count(),c) for (r,a),c in terms.items()}),
          'evaluated',3**h,'type patterns.')
    if h==4:
        # Independently check every actual F3 key value and nonzero global shift.
        for tau in product(range(3),repeat=4):
            for sign in (1,-1):
                for key in product(range(4),repeat=4):
                    pair=[tuple((t+sign)%3 if k==3 else k for k,t in zip(key,tau)),
                          tuple(t if k==3 else k for k,t in zip(key,tau))]
                    right,left=pair
                    assert all(int(v==(t+sign)%3)-int(u==(t+sign)%3)==(k==3)
                               for v,u,t,k in zip(right,left,tau,key))
        print('native trit bit difference: verified',3**4*2*4**4,'raw boundary patterns.')

def compile_three(h):
    # Expand prod(1 - sum_k s_k).  Here s_k=nonmatching raw base color k.
    terms=Counter()
    for word in product((-1,0,1,2),repeat=h):
        c=min(range(3),key=word.count)
        rare=sum(1<<g for g,k in enumerate(word) if k==c)
        sign=(-1)**sum(k>=0 for k in word)
        for a in subsets(rare):
            tests=tuple(-1 if a>>g&1 else k for g,k in enumerate(word))
            terms[c,a,tests] += sign*(-1)**a.bit_count()
    return {k:v for k,v in terms.items() if v}

def three_cut_test(h):
    terms=compile_three(h)
    assert max(a.bit_count() for (_,a,_) in terms)<=h//3
    for key in product(range(4),repeat=h):
        value=0
        for (c,a,tests),weight in terms.items():
            if all((z==3 if a>>g&1 else (t<0 or (c if z==3 else z)==t))
                   for g,(z,t) in enumerate(zip(key,tests))):
                value+=weight
        assert value==int(all(z==3 for z in key))
    print('synchronized three-phase h:',h,'integer terms',len(terms),'max key support',max(a.bit_count() for _,a,_ in terms),
          'evaluated',4**h,'type patterns.')

if __name__=='__main__':
    one_cut_test(4)
    three_cut_test(4)
