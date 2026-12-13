// Six binary positions. Generate a dual vector, then verify it separately
// on the entire Boolean lattice with no group reduction or elimination.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using namespace std;
using Word = uint64_t;
constexpr int U = 21;
constexpr int N = 1 << U;

static vector<int> exponents() {
    vector<int> E;
    for (int i = 1; i < 63; ++i)
        if (__builtin_popcount(i) <= 2) E.push_back(i);
    assert(E.size() == U);
    return E;
}

static vector<unsigned char> generate() {
    vector<int> E = exponents();
    vector<int> pi(N), rep(N), sum(N), row(N,-1);
    for (int i=0; i<U; ++i) {
        const auto p=find(E.begin(),E.end(),4*E[i]%63);
        assert(p!=E.end());
        pi[1<<i] = 1<<(p-E.begin());
    }
    for (int i=1; i<N; ++i) {
        const int b=i&-i;
        pi[i]=pi[i^b]|pi[b];
        sum[i]=(sum[i^b]+E[__builtin_ctz(b)])%63;
    }
    vector<vector<int>> cases(U+1), equations(U+1);
    for (int i=0; i<N; ++i) {
        int c=rep[i]=min({i,pi[i],pi[pi[i]]});
        if (c==i) cases[__builtin_popcount(i)].push_back(i);
    }
    int nr=0,nc=0;
    for (const auto& v:cases) for (int i:v) {
        int h=(63-sum[i])%63;
        if (!h || __builtin_popcount(h)>1) row[i]=nr++;
        if (i && __builtin_popcount(h)<=1) {
            equations[__builtin_popcount(i)].push_back(i);
            ++nc;
        }
    }
    for (int i=0; i<N; ++i) row[i]=row[rep[i]];
    cout<<"reduced variables "<<nr<<" equations "<<nc<<'\n';
    // A short pivot is kept as a list of original equations, longer ones
    // as bit vectors. The current equation is a dense scratch vector t.
    vector<vector<Word>> piv(nr);
    vector<vector<int>> recipes(nr);
    vector<Word> t((nr+63)/64);
    int dep=0;
    for (const auto& block:equations) for (int x:block) {
        int top=0;
        vector<int> recipe{x};
        auto add=[&](int e) {
            t[0]^=1;
            for (int y=(e-1)&e; y; y=(y-1)&e) if (row[y]>=0) {
                int v=row[y];
                t[v>>6]^=Word(1)<<(v&63);
                top=max(top,v>>6);
            }
        };
        add(x);
        while (true) {
            while (top && !t[top]) --top;
            if (!t[top]) {++dep; break;}
            int u=64*top+63-__builtin_clzll(t[top]);
            assert(u>0);
            if (piv[u].empty() && recipes[u].empty()) {
                if (recipe.size()<=32) recipes[u]=recipe;
                else piv[u].assign(t.begin(),t.begin()+top+1);
                fill(t.begin(),t.begin()+top+1,0);
                break;
            }
            if (recipes[u].empty()) {
                for (int j=0; j<=top; ++j) t[j]^=piv[u][j];
                recipe.resize(33); // keep the resulting pivot dense
            } else {
                for (int y:recipes[u]) add(y);
                if (recipe.size()<=32)
                    recipe.insert(recipe.end(),recipes[u].begin(),recipes[u].end());
            }
        }
    }
    cout<<"reduced rank "<<nc-dep<<" dependencies "<<dep<<'\n';
    t.assign(t.size(),0);
    t[0]=1;
    for (int i=1; i<nr; ++i) if (!piv[i].empty() || !recipes[i].empty()) {
        int j=0;
        for (int l=0; l<int(piv[i].size()); ++l)
            j^=__builtin_parityll(t[l]&piv[i][l]);
        for (int x:recipes[i]) {
            j^=1;
            for (int y=(x-1)&x; y; y=(y-1)&x)
                if (row[y]>=0) j^=int((t[row[y]>>6]>>(row[y]&63))&1);
        }
        if (j) t[i>>6]|=Word(1)<<(i&63);
    }
    vector<unsigned char> result(N);
    for (int i=0; i<N; ++i) if (row[i]>=0)
        result[i]=(t[row[i]>>6]>>(row[i]&63))&1;
    return result;
}

static void verify(const vector<unsigned char>& y) {
    const auto E=exponents();
    auto z=y;
    for (int i=0; i<U; ++i)
        for (int j=0; j<N; ++j)
            if (j&(1<<i)) z[j]^=z[j^(1<<i)];
    assert(y[0]==1);
    int tested=0,zero=0,weight=0;
    for (int S=0; S<N; ++S) {
        int h=0;
        for (int i=0; i<U; ++i)
            if ((S>>i)&1) h+=63-E[i];
        h%=63;
        weight+=y[S];
        if (h && (h&(h-1))==0) assert(y[S]==0);
        if (S && (h==0 || (h&(h-1))==0)) {
            assert((z[S]^y[S])==0);
            ++tested;
            zero+=h==0;
        }
    }
    cout<<"full lattice "<<N<<" dual weight "<<weight
        <<" equations "<<tested<<" zero-residue equations "<<zero<<'\n';
}

int main() {
    verify(generate());
}
