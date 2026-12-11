"""Exact true-edge tests of the two-bank decoder; no database elements are encoded as bits."""
from collections import Counter


class Field:
    # Elements x+yu have integer code x+py; u²=m+lu for degree two.
    def __init__(self, p, degree=1, m=0, l=0):
        self.p, self.q, self.m, self.l = p, p**degree, m, l
        add = [[(x%p+y%p)%p+p*((x//p+y//p)%p) for y in range(self.q)] for x in range(self.q)]
        mul = [[((x%p)*(y%p)+m*(x//p)*(y//p))%p+
                p*(((x%p)*(y//p)+(x//p)*(y%p)+l*(x//p)*(y//p))%p)
                for y in range(self.q)] for x in range(self.q)]
        self.add, self.mul = add, mul
        self.neg = [next(y for y in range(self.q) if add[x][y] == 0) for x in range(self.q)]
        self.inv = [None]+[next(y for y in range(self.q) if mul[x][y] == 1) for x in range(1,self.q)]

    def safe_inverse(self, x):
        flag = int(x==0)
        denominator = self.add[x][flag]
        assert denominator
        return self.mul[1-flag][self.inv[denominator]]


def test(field, d=2):
    k=d*d
    names=1 << k.bit_length()
    test_rows=0
    for target in range(2*k):
        is_y, j = divmod(target,k)
        row,col = divmod(j,d)
        right_queries=Counter()
        for v in range(1<<d):
            w=v^(1<<row)
            sign=field.neg[1] if v & (1<<row) else 1
            for a in range(names):
                b=a^(j+1) if is_y else a
                for t in range(field.q):
                    right_queries[(w,b,t)] += 1
                    inv=field.safe_inverse(t)
                    sq=field.mul[t][t]
                    for unit in range(2*k):
                        yunit, loc=divmod(unit,k)
                        r,c=divmod(loc,d)
                        def wire(mask,name):
                            weight=int(c==col and bool(mask & (1<<r)))
                            first=field.mul[weight][t if yunit else 1]
                            second=field.mul[weight][(sq if name==0 else 1) if yunit else 0]
                            extra=int(yunit==1 and name==loc+1)
                            return first,second,extra
                        left,right=wire(v,a),wire(w,b)
                        def diff(h):
                            return field.mul[sign][field.add[right[h]][field.neg[left[h]]]]
                        if not is_y:
                            factor=inv if a==0 else t
                            output=field.add[diff(0)][field.neg[field.mul[factor][diff(1)]]]
                        elif a==0:
                            output=right[2]
                        elif b==0:
                            output=left[2]
                        else:
                            output=diff(1)
                        assert output == int(target==unit)
                        test_rows+=1
        assert len(right_queries)==(1<<d)*names*field.q and set(right_queries.values())=={1}
    print(f"F{field.q}: complete marginal permutation for all {2*k} targets; "
          f"{test_rows} native unit rows checked at all fair/native seeds")


if __name__=='__main__':
    for field in (Field(2),Field(3),Field(5),Field(2,2,1,1),Field(3,2,2,0)):
        test(field)
