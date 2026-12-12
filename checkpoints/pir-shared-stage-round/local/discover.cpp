// Optional reconstruction of the 2-row gap-1 and 3-row gap-0 certificates.
// Write p21.txt and p30.txt to an empty SCRATCH directory. No external IO.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <queue>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
using I=uint32_t;

struct System {
    vector<I> labels;
    vector<set<int>> rows,cols;
    unordered_map<I,int> ids;
    // Each column is the list of derivative constraints with coefficient one.
    void insert(I rep, vector<I> list) {
        sort(list.begin(),list.end());
        int k=0;
        for (I v:list) {
            if (k && v==list[k-1]) --k;
            else list[k++]=v;
        }
        if (!k) return;
        int n=labels.size();
        labels.push_back(rep);
        cols.emplace_back();
        for (int i=0;i<k;++i) {
            int j=ids.emplace(list[i],ids.size()).first->second;
            if (j==int(rows.size())) rows.emplace_back();
            rows[j].insert(n);
            cols[n].insert(j);
        }
    }
    // Mark the prescribed leading column as 1. Pivot only on lower-degree
    // columns. Pick a shortest row and then its sparsest eligible column.
    void solve(const string& file) {
        priority_queue<pair<int,int>> todo;
        for (int i=0;i<int(rows.size());++i) todo.emplace(-int(rows[i].size()),i);
        vector<pair<int,vector<int>>> elim;
        while (!todo.empty()) {
            auto [s,i]=todo.top();
            todo.pop();
            auto& r=rows[i];
            if (!s || s!=-int(r.size())) continue;
            int p=-1;
            for(int j:r)
                if(j && (p<0 || cols[j].size()<cols[p].size())) p=j;
            assert(p>0);
            elim.emplace_back(p,vector<int>(r.begin(),r.end()));
            vector<int> tmp(cols[p].begin(),cols[p].end());
            for (int h:tmp) {
                if (h==i) continue;
                auto& u=rows[h];
                for(int j:r) {
                    if (!u.erase(j)) {u.insert(j); cols[j].insert(h);}
                    else cols[j].erase(h);
                }
                if (!u.empty()) todo.emplace(-int(u.size()),h);
            }
            for(int j:r) cols[j].erase(i);
            r.clear();
        }
        vector<char> x(labels.size());
        x[0]=1;
        for(auto it=elim.rbegin();it!=elim.rend();++it)
            for(int j:it->second) if (j!=it->first) x[it->first] ^= x[j];
        ifstream old(file);
        assert(!old && "use an empty scratch directory");
        ofstream out(file);
        assert(out);
        for(int j=0;j<int(labels.size());++j) if(x[j]) out << labels[j] << '\n';
        cout << file << " search: " << labels.size() << " columns, " << rows.size()
             << " equations, " << elim.size() << " pivots\n";
    }
};

template<int d> struct Search {
    // Both searches have seven point coordinates. For d=2 the last five
    // positions rotate. For d=3, the first three positions rotate with
    // the rows and a second factor rotates positions 3,4,5 (zero based).
    static constexpr int nv=(d==2?1:3), nu=(d==2?5:3);
    I turn[nv][nu][128]{};
    System sys;
    Search() {
        for (int j=0;j<nv;++j) for (int k=0;k<nu;++k)
            for(int a=0;a<128;++a) for(int h=0;h<7;++h) if(a&(1<<h)) {
                int c=h;
                if(h<d) c=(h+j)%d;
                else if(h<d+nu) c=d+(h-d+k)%nu;
                turn[j][k][a] |= 1u<<c;
            }
    }
    I rot(I w,int j,int k) const {
        I v=turn[j][k][w&127];
        for(int row=0;row<d;++row)
            v |= turn[j][k][(w>>(7+7*row))&127] << (7+7*((row+j)%d));
        return v;
    }
    I leader(I w) const {
        I v=w;
        for(int j=0;j<nv;++j) for(int k=0;k<nu;++k) v=min(v,rot(w,j,k));
        return v;
    }
    void add(I w) {
        vector<I> list;
        // Orbit *sum*. Inside a mu orbit the output multiplicity has
        // the parity of its stabilizer, which has odd order.
        for(int j=0;j<nv;++j) for(int i=1;i<=(d==2?2:1);++i) {
            I m=rot(w,j,0);
            I s=(m>>(7*i))&127;
            for (I a=s;a;a=(a-1)&s) {
                I v=(m^(a<<(7*i)))|a;
                I tag=v;
                for(int k=1;k<nu;k++) tag=min(tag,rot(v,0,k));
                if (d==2) tag|=I(i)<<21;
                list.push_back(tag);
            }
        }
        sys.insert(w,list);
    }
    void run() {
        I top=128-(1<<d);
        for(int j=0;j<d;++j) top |= 1u << (7+8*j);
        add(top);
        for(I x=0;x<128;++x) if (__builtin_popcount(x)<4)
        for(I y=1;y<128;++y) for(I z=1;z<128;++z) {
            I h=x|y|z, w=x|(y<<7)|(z<<14);
            if constexpr(d==2) {
                if (h==127 && __builtin_popcount(w)<=8 && w==leader(w)) add(w);
            } else {
                if (__builtin_popcount(w)-__builtin_popcount(h)>2) continue;
                for(I f=h;;f=(f-1)&h) {
                    I t=w|((f^(127^h))<<21);
                    if(__builtin_popcount(t)<=9 && t==leader(t)) add(t);
                    if(!f) break;
                }
            }
        }
        sys.solve(d==2?"p21.txt":"p30.txt");
    }
};
int main() {
#ifdef NDEBUG
#error "Keep assertions enabled"
#endif
    Search<2>().run();
    Search<3>().run();
}
