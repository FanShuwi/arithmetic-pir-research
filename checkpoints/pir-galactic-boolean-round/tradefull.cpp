// Independent check for the binary 3 x 3 minimum, no orbit table.
// Here the LOW base-8 digit is column 1, opposite to ranktrades.py.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

using namespace std;
using Subset = array<uint64_t, 8>;

int value(int x, int z) {
    return ((z & 1) ? (x & 7) : 0) ^ ((z & 2) ? ((x/8) & 7) : 0)
         ^ ((z & 4) ? (x/64) : 0);
}

int parity(int a) { return __builtin_parity((unsigned) a); }
bool present(const Subset &s, int x) { return (s[x/64] >> (x%64)) & 1; }
void drop(Subset &s, int x) { s[x/64] &= ~(1ULL << (x%64)); }

struct Plane {
    int id[512] = {};
    int count[512] = {};
    vector<int> fiber[512];
};
Plane tests[14];
vector<Subset> filters[8];
int index_zero[8][8];

void init() {
    for (int z=1; z<8; z++) {
        for (int a=0; a<8; a++) for (int b=a+1; b<8; b++) {
            Subset s{};
            for (int x=0; x<512; x++) {
                int c = value(x, z);
                if (c!=a && c!=b) s[x/64] |= 1ULL << (x%64);
            }
            if (!a) index_zero[z][b] = filters[z].size();
            filters[z].push_back(s);
        }
    }
    // Evaluate on all nonzero elements of a plane for X and for X^t.
    for (int j=0; j<14; j++) for (int x=0; x<512; x++) {
        int a=0;
        for (int z=1; z<8; z++) if (!parity(z & (1+j%7))) {
            int y=0;
            if (j<7) y=value(x,z);
            else for (int u=1; u<=4; u*=2) if (parity(z & value(x,u))) y ^= u;
            a=8*a+y;
        }
        tests[j].id[x] = a;
        tests[j].fiber[a].push_back(x);
    }
}

template<class Function>
void each(const Subset &s, Function f) {
    for (int i=0; i<8; i++) {
        uint64_t bits = s[i];
        for (; bits; bits &= bits-1) f(i*64 + __builtin_ctzll(bits));
    }
}

int prune(Subset &s, int n) {
    int pending[512], tail=0, head=0;
    each(s,[&](int x) {
        for (auto &t : tests) t.count[t.id[x]]++;
    });
    each(s,[&](int x) {
        for (auto &t : tests) if (t.count[t.id[x]] == 1) {
            pending[tail++]=x;
            drop(s,x);
            break;
        }
    });
    while (head<tail) {
        int x=pending[head++];
        for (auto &t : tests) {
            int u=t.id[x];
            if (--t.count[u]==1)
                for (int y : t.fiber[u]) if (present(s,y)) {
                    pending[tail++]=y;
                    drop(s,y);
                }
        }
    }
    each(s,[&](int x) {
        for (auto &t : tests) t.count[t.id[x]]=0;
    });
    return n-tail;
}

long long total;
map<int,int> hist;

void check(Subset s) {
    int n=0;
    for (auto f : s) n+=__builtin_popcountll(f);
    total++;
    n=prune(s,n);
    if (!n) return;
    hist[n]++;
    int sign[512]={}, todo[512], head=0, tail=0;
    for (int x=0; x<512; x++) if (present(s,x)) {
        sign[x]=1;
        todo[tail++]=x;
        break;
    }
    while (head<tail) {
        int x=todo[head++];
        for (const auto &t : tests) {
            int other=-1, count=0;
            for (int y : t.fiber[t.id[x]]) if (y!=x && present(s,y)) {
                count++;
                other=y;
            }
            if (count!=1) continue;
            if (!sign[other]) {
                sign[other]=-sign[x];
                todo[tail++]=other;
            } else assert(sign[other]==-sign[x]);
        }
    }
    assert(tail==n);
    for (const auto &t : tests) for (const auto &members : t.fiber) {
        int v=0;
        for (int y : members) v+=sign[y];
        assert(!v);
    }
}

Subset cap(Subset a, const Subset &b) {
    for (int i=0; i<8; i++) a[i]&=b[i];
    return a;
}

int main() {
    init();
    // Translate so that zero is one of the two omitted values at inputs 1,2,4.
    // Up to input permutation and output GL the three remaining values
    // have these four types: aaa, aab, ab(a+b), abc independent.
    for (auto ab : vector<pair<int,int>>{{1,1},{1,2},{2,3},{2,4}}) {
        auto start=cap(cap(filters[1][index_zero[1][1]],
                           filters[2][index_zero[2][ab.first]]),
                           filters[4][index_zero[4][ab.second]]);
        for (const auto &a : filters[3]) for (const auto &b : filters[5])
            for (const auto &c : filters[6]) {
                auto s=cap(cap(cap(start,a),b),c);
                for (const auto &d : filters[7]) check(cap(s,d));
            }
        cout<<"tested "<<total;
        for (auto [x,n] : hist) cout<<" size "<<x<<" count "<<n;
        cout<<endl;
    }
    assert(hist.size()==2 && hist[40]==44 && hist[48]==107);
}
