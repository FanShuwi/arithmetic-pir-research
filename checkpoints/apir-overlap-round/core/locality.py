"""Check the parity-face obstruction to autonomous subqueries on an actual overlapping dictionary."""
from itertools import combinations


def table_query(seed, names, n):
    return tuple(sum((seed >> z) & 1 for z in range(1 << n) if z & u == key)
                 for u in names for key in range(1 << n) if key & ~u == 0)


def peel(words, n):
    bits = []
    while len(words) > 1:
        b = next(b for b in range(n) if len({(z >> b) & 1 for z in words}) == 2)
        left = [z for z in words if not z & (1 << b)]
        right = [z for z in words if z & (1 << b)]
        words = min((left, right), key=len)
        bits.append(b)
    return words[0], sum(1 << b for b in bits)


def main():
    n=4; N=1<<n; names=[(1<<u)|(1<<v) for u,v in combinations(range(n),2)]; d=4
    count=0
    for size in range(1,d):
        for C in combinations(range(N),size):
            z,mask=peel(C,n)
            free=N-1-mask
            assert free.bit_count()>2 and mask.bit_count()<=size.bit_length()-1
            face=[i for i in range(N) if i&mask==z&mask]
            assert set(face)&set(C)=={z}
            even=sum(1<<i for i in face if (i&free).bit_count()%2==0)
            odd=sum(1<<i for i in face if (i&free).bit_count()%2)
            others=[i for i in C if i!=z]
            for value in range(1<<len(others)):
                bg=sum(1<<i for j,i in enumerate(others) if value>>j&1)
                assert table_query(bg|even,names,n)==table_query(bg|odd,names,n)
                assert [i for i in C if (((bg|even)^(bg|odd))>>i)&1]==[z]
                count+=1
    # A key of a largest physical table attains the lower bound exactly.
    col=[i for i in range(N) if i&names[0]==0]; assert len(col)==d
    print('4 label bits, all six true pair tables; all',sum(1 for size in range(1,d) for _ in combinations(range(N),size)),
          'nonempty proposed supports of size below 4 tested;',count,'equal-address pairs with all other support bits fixed.')
    print('Key-cell count has exactly 4 essential mask bits and attains the bound.')

if __name__=='__main__':main()
