// Independent full truth tables, including all 2^28 inputs in the largest test.
// Compile in local/ with g++ -std=c++17 -O3 truth.cpp -o /tmp/check-truth
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using I = uint32_t;
using L = uint64_t;
static I turn(I word, int i, int j, int d, int b, int q) {
    int n = d+b;
    I out = 0;
    for (int row = 0; row <= d; ++row)
        for (int col = 0; col < n; ++col) {
            if (!((word >> (n*row+col)) & 1)) continue;
            int r = row, c = col;
            if (d == 3) {
                if (r) r = (r-1+i)%3 + 1;
                if (c < 3) c = (c+i)%3;
                else if (c < 6) c = (c-3+j)%3 + 3;
            } else if (q && c >= 2) c = (c-2+j)%5 + 2;
            out ^= I(1) << (n*r+c);
        }
    return out;
}
static void test(int d, int b, int q) {
    int n = d+b, m = n*(d+1);
    I size = I(1) << m;
    vector<L> vals(size/64);
    string file = "p" + to_string(d) + to_string(q) + ".txt";
    ifstream f(file);
    assert(f);
    I w;
    while (f >> w) {
        assert(w < size);
        for (int i = 0; i < (d==3?3:1); ++i)
            for (int j = 0; j < (d==3?3:q?5:1); ++j) {
                I a = turn(w,i,j,d,b,q);
                vals[a/64] ^= L(1) << (a%64);
            }
    }
    assert(f.eof());
    I lead = ((I(1)<<b)-1)<<d;
    for (int i=0;i<d;i++) lead |= I(1) << (n*(i+1)+i);
    I mask = (I(1)<<n)-1;
    int seen = 0;
    for (I k=0;k<size/64;k++) {
        L c = vals[k];
        while (c) {
            I a = 64*k + __builtin_ctzll(c);
            if (__builtin_popcount(a&mask) >= b-q) {
                assert(a == lead);
                seen++;
            }
            c &= c-1;
        }
    }
    assert(seen==1);
    // Boolean subset zeta transform, first six input bits inside one word.
    for (int i=0;i<6;i++) {
        L pick = 0;
        for (int j=0;j<64;j++) if (!(j&(1<<i))) pick |= L(1)<<j;
        for (auto& c : vals) c ^= (c&pick) << (1<<i);
    }
    for (I step=1;step<size/64;step*=2)
        for (I k=0;k<size/64;k+=2*step)
            for (I j=k;j<k+step;j++) vals[j+step] ^= vals[j];
    auto ev = [&](I a) {return (vals[a/64] >> (a%64)) & 1;};
    uint64_t ones = 0;
    for (I a=0;a<size;a++) {
        auto v = ev(a);
        ones += v;
        for (int r=1;r<=d;r++)
            assert(v == ev(a ^ ((a&mask) << (r*n))));
    }
    cout << file << " assignments=" << size << " ones=" << ones
         << " row-toggle checks=" << L(d)*size << " all equal\n";
}
int main() {
#ifdef NDEBUG
#error "Do not disable assertions"
#endif
    test(2,3,0);
    test(2,5,1);
    test(3,4,0);
}
