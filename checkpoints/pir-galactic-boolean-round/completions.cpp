// C++17. One free row, binary, same bank up to signed coordinate permutations.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
using W=uint32_t;
int low(W w){return __builtin_ctz(w);}
int wt(W w){return __builtin_popcount(w);}

template<int n> struct Exhaust {
    static constexpr int N=1<<n, d=n-1, U=1<<d, bits=(n+1)*d;
    using C=array<int,2*n>;
    using V=array<int,N>;
    using P=array<int,n>;
    struct LUT {
        W tbl[4][256]{};
        W operator()(W x)const{
            return tbl[0][x&255]^tbl[1][x>>8&255]^tbl[2][x>>16&255]^tbl[3][x>>24];
        }
    };
    struct EdgeMap {
        static constexpr int H=8192;
        W keys[H],values[H]{};
        int slots[H],cnt=0;
        int slot(W v){
            int k=(v*2654435761u)>>(32-13);
            while(values[k]&&keys[k]!=v) k=(k+1)&(H-1);
            return k;
        }
        void add(W v,W x){
            int k=slot(v);
            if(!values[k]){slots[cnt++]=k;keys[k]=v;}
            values[k]|=x;
        }
        void clear(){while(cnt)values[slots[--cnt]]=0;}
    } rights;
    vector<LUT> perm;
    vector<V> relabel;
    LUT translate[N];
    vector<uint8_t> seen;
    map<pair<int,int>,int> hist;
    int best=-1,objects=0,nonempty=0,marked=0;
    C winner{};
    Exhaust() : seen(1<<bits) {
        auto lut=[](V pi) {
            LUT t{};
            for(int i=0;i<N;i++)for(int x=0;x<256;x++) if((x>>(i%8))&1)
                t.tbl[i/8][x]|=1u<<pi[i];
            return t;
        };
        P p; iota(p.begin(),p.end(),0);
        do{
            V a{};
            for(int x=1;x<N;x++)a[x]=a[x&(x-1)]|(1<<p[low(x)]);
            perm.push_back(lut(a));
            if(p[n-1]==n-1)relabel.push_back(a);
        }while(next_permutation(p.begin(),p.end()));
        for(int t=0;t<N;t++){
            V a{};for(int x=0;x<N;x++)a[x]=x^t;
            translate[t]=lut(a);
        }
    }
    C unrank(int key) {
        C c{};
        for(int j=0;j<d;j++) {c[2*j]=1<<j;c[2*j+1]=(key>>(d*j))&(U-1);}
        c[2*d]=(key>>(d*d))&(U-1);
        c[2*d+1]=key>>(d*n);
        return c;
    }
    // Enumerate every choice of an omitted pair, and one column per
    // other pair. For independent choices compute the unique coordinates.
    vector<W> bank_and_orbit(C c) {
        W coeff[2*n]={};
        for(int omit=0;omit<n;omit++){
            P order{};int pos=0;
            for(int j=0;j<n;j++)if(j!=omit)order[pos++]=j;
            for(int z=0;z<U;z++){
                V inv{};bool basis=true;
                inv[0]=1;
                for(int j=0;j<d;j++){
                    int co=c[2*order[j]+(z>>j&1)];
                    if(inv[co]){basis=false;break;}
                    for(int x=0;x<U;x++) if(inv[x]&&inv[x]<=(1<<j))
                        inv[x^co]=inv[x]+(1<<j);
                }
                if(!basis)continue;
                int target=(z&((1<<omit)-1))+((z>>omit)<<(omit+1));
                coeff[2*omit]|=1u<<target;
                coeff[2*omit+1]|=1u<<(target+(1<<omit));
                P other{};
                for(int j=0;j<d;j++)other[j]=inv[c[2*order[j]+1-(z>>j&1)]]-1;
                int a=inv[c[2*omit]]-1,b=inv[c[2*omit+1]]-1;
                auto mark=[&](int key){
                    if(!seen[key]){seen[key]=1;marked++;}
                };
                for(const V &p:relabel){
                    int key=0;
                    for(int j=0;j<d;j++)key|=p[other[j]]<<(d*low(p[1<<j]));
                    mark(key|(p[a]<<(d*d))|(p[b]<<(d*n)));
                    mark(key|(p[b]<<(d*d))|(p[a]<<(d*n)));
                }
            }
        }
        vector<W> words{0};
        for(W row:coeff){
            if(find(words.begin(),words.end(),row)!=words.end())continue;
            int size=words.size();
            for(int j=0;j<size;j++)words.push_back(row^words[j]);
        }
        return words;
    }
    W nbr[N]{}, used;
    int mate[N];
    bool augment(int x){
        for(W s=nbr[x];s;s&=s-1){
            int y=low(s);
            if((used>>y)&1)continue;
            used|=1u<<y;
            if(mate[y]<0||augment(mate[y])){mate[y]=x;return true;}
        }
        return false;
    }
    int score(const vector<W> &bank) {
        rights.clear();fill(nbr,nbr+N,0);
        for(W g:bank)for(int y=0;y<N;y++)if(!((g>>y)&1))
            rights.add(translate[y](g),1u<<y);
        // Centre both tables at the proposed target, then require the
        // same bit string after toggling position zero on one side.
        for(W f:bank)for(W s=f;s;s&=s-1){
            int x=low(s);W centred=translate[x](f)^1u;
            for(const auto &p:perm){
                W yset=rights.values[rights.slot(p(centred))];
                nbr[x]|=yset;
                for(W a=yset;a;a&=a-1)nbr[low(a)]|=1u<<x;
            }
        }
        int cnt=0;fill(mate,mate+N,-1);
        for(int x=0;x<N;x++){used=0;cnt+=augment(x);}
        return cnt;
    }
    void run(){
        for(int u=0;u<(1<<bits);u++) if(!seen[u]){
            C c=unrank(u);
            auto bank=bank_and_orbit(c);
            assert(seen[u]&&bank.size()>=2&&bank.size()<=2*N);
            int sc=score(bank);objects++;nonempty+=(sc>0);
            hist[{low(bank.size()),sc}]++;
            if(sc>best){winner=c;best=sc;}
        }
        assert(marked==(1<<bits));
        cout<<"n="<<n<<" charts="<<marked<<" nonzero orbits="<<objects<<" positive="<<nonempty<<" maximum="<<best<<" first columns";
        for(int t:winner)cout<<" "<<t;
        cout<<"\n";
        int old=0;
        for(const auto &e:hist){
            if(e.first.first!=old){
                old=e.first.first;cout<<"\n  rank "<<old<<" (matching:count)";
            }
            cout<<" "<<e.first.second<<":"<<e.second;
        }
        cout<<endl;
    }
};
int main(){
    Exhaust<3>().run();
    Exhaust<4>().run();
    Exhaust<5>().run();
}
