"""Exact symbolic checks on the multiple-center principal-part experiment."""
import sympy as sp
from itertools import combinations

t=sp.symbols('t')
roots=[-3,1,6]
P=sp.prod(t-r for r in roots)
exponents=[(1,-2,0),(0,2,-1),(-2,1,1),(3,0,2)]
fs=[sp.prod((t-r)**e for r,e in zip(roots,row)) for row in exponents]
A=[[] for _ in fs]
for j,row in enumerate(exponents):
    B=sum(e*sp.div(P,t-r,t)[0] for e,r in zip(row,roots))
    a=sp.Integer(1)
    for u in range(4):
        assert sp.cancel(sp.diff(fs[j],t,u)/fs[j]*P**u - a)==0
        assert sp.degree(a,t)<=u*(len(roots)-1)
        A[j].append(a)
        a=sp.expand(P*sp.diff(a,t)+(B-u*sp.diff(P,t))*a)
for h in range(1,5):
    table=sp.Matrix(h,h,lambda u,j:A[j][u])
    numerator=sp.expand(table.det())
    assert numerator!=0 and sp.degree(numerator,t)<=(len(roots)-1)*h*(h-1)//2
    # No symbolic outcome depends on a choice of characteristic or tolerance.
    for value in [-6,-2,0,2,8]:
        lhs=sp.Matrix(h,h,lambda u,j:sp.diff(fs[j],t,u).subs(t,value)).det()
        rhs=sp.prod(fs[j].subs(t,value) for j in range(h))*numerator.subs(t,value)/P.subs(t,value)**(h*(h-1)//2)
        assert lhs==rhs
print('Q(t), four rows, three shared centers: all exact derivative polynomials and four prefix Wronskians verified')
f=sp.factor(sum(c*y for c,y in zip([2,-1,3,-2],fs)))
poly=sp.Poly(sp.fraction(f)[0],t)
assert poly.count_roots(-sp.oo,sp.oo)<=4*(3+2*10)+3
print('Signed sample combination: exact Sturm count of distinct real roots =',poly.count_roots(-sp.oo,sp.oo))
