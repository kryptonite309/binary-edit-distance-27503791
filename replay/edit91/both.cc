// Rectangular edit alignment automaton. Based on Kawane's L frontier
// (Zenodo 25249430). Here both arms have depth six.
// Consecutive reduced-cost differences are stored as base-eight digits.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using U=uint32_t;
using Key=uint64_t;
static_assert(std::endian::native==std::endian::little);
constexpr int W=6, H=6, inf=63;
#ifndef WX
#define WX 6
#endif
#ifndef WY
#define WY 6
#endif
static_assert(WX==6 && WY==6);
static constexpr U mask(int k){return (1u<<k)-1;}
[[noreturn]] static void fail(string what){cerr<<"FAIL "<<what<<endl;exit(1);}
// A stored value encodes twice the cost after completion, discounted by
// one exactly when the alternative already wins the lexicographic tie.
struct Arm {
    int f[W+2], last, count, run;
    Arm():f{inf,inf,inf,inf,inf,inf,inf,inf},last(0),count(0),run(0){}
    explicit Arm(U u):Arm(){
        int prev=0;
        for(int r=1;r<=W;r++) {
            int z=u&7;u>>=3;
            if(z<7){prev+=z;f[r]=prev;}
        }
        last=u&63;count=(u>>6)&7;run=u>>9;
    }
    U pack() const{
        U u=0;
        int prev=0;
        assert(run>=0 && run<=W && count>=0 && count<=H);
        for(int r=1;r<=W;r++){
            U z=7;
            if(f[r]!=inf){
                if(!(r>run && f[r]>=prev && f[r]<=prev+6 && f[r]<=4*r))fail("code width");
                z=U(f[r]-prev);prev=f[r];
            }
            u|=z<<(3*(r-1));
        }
        return u|U((run<<9)|(count<<6)|last)<<18;
    }
    int history(int bit) const{
        return bit<0 ? 0 : ((1<<(count+1))|((last&mask(count))<<1)|bit);
    }
    int live() const{ return max(count, (f[W]!=inf||run==W)?W:0); }
    void flip(){last^=mask(live());}
};
struct Node {
    Arm d[2];
    Node()=default;
    explicit Node(Key k):d{Arm(U(k)),Arm(U(k>>32))}{}
    Key pack() const{return Key(d[0].pack())|(Key(d[1].pack())<<32);}
    bool normalize(){
        bool f=(d[0].count?d[0].last:d[1].last)&1;
        if(f){d[0].flip();d[1].flip();}
        return f;
    }
};
// Symbols are 00, 11, 01, 10, D0, D1, I0, I1, in that order.
constexpr int first[]={0,1,0,1,0,1,-1,-1}, second[]={0,1,1,0,-1,-1,0,1};
inline int charge(int score,int delta){return score==inf?inf:score+delta;}
static bool advance_col(const Node& in,int a,Node& out){
    const int word[2]={first[a],second[a]};
    for(int side=0;side<2;side++){
        const auto& p=in.d[side]; auto& t=out.d[side];
        const int x=word[side],y=word[side^1],limit=side==0?WX:WY;
        if(y<0){ // actual gap consuming this arm
            if(in.d[side^1].run) return false;
            t.run=min(limit,1+p.run);
            for(int r=t.run+1;r<=limit;r++) t.f[r]=p.f[r-1];
        }else if(x<0){ // actual gap consuming the opposite arm
            if(p.run) return false;
            for(int r=limit;r>=0;r--){
                int crossed=charge(p.f[r+1],2*(((p.last>>r)&1)!=y)-4);
                t.f[r]=min({crossed,p.f[r],t.f[r+1]});
            }
            if(t.f[0]<0) return false;
        }else{
            const int fee=2*(x!=y);
            for(int r=limit;r>=1;r--){
                int diagonal=2*(((p.last>>(r-1))&1)!=y)-fee;
                if(r<=p.run) diagonal--; // earlier actual gap replaced by diagonal
                else diagonal=charge(p.f[r],diagonal);
                int up= r==1 ? 0 : r==p.run+1 ? -(side==1) : p.f[r-1];
                t.f[r]=min({diagonal,charge(up,4-fee),t.f[r+1]});
            }
            if(t.f[1]<0) return false;
        }
        t.count=min(H,p.count+int(x>=0));
        t.last=(x<0?p.last:2*p.last+x)&mask(t.live());
    }
    return true;
}
constexpr int supports[]={3,5,9,15,17,23,27,29,33,39,43,45,51,53,57,63,65,71,75,77,83,85,89,95,99,101,105,111,113,119,123,125};
static int feature(int code,int subset){
    return bit_floor(unsigned(code))<=unsigned(subset)?0:1-2*int(popcount(unsigned((code ^ bit_floor(unsigned(code)))&subset))&1);
}
static U rawtype(const Node& n,int a){
    return (U(a/2)<<16)|(n.d[0].history(first[a])<<8)|n.d[1].history(second[a]);
}
// Standard SplitMix64 finalizer. Used only for graph construction.
static Key mix(Key u){
    u=(u^(u>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    u=(u^(u>>27))*UINT64_C(0x94d049bb133111eb);
    return u^(u>>31);
}
template<class T> void dump(const string& path,const vector<T>& xs){
    ofstream f(path,ios::binary);
    f.write(reinterpret_cast<const char*>(xs.data()),xs.size()*sizeof(T));
    f.close(); if(!f)fail(path);
}
static void test_words(){
    unsigned long long checked=0;
    for(int n=0;n<=8;n++){
        unsigned before=checked;
        for(int x=0;x<(1<<n);x++)for(int y=0;y<(1<<n);y++){
            // Ordinary suffix edit DP. First minimizing step fixes lexicographic ties.
            int d[9][9]{},op[9][9]{};
            for(int i=n;i>=0;i--)for(int j=n;j>=0;j--){
                if(i==n && j==n)continue;
                int l=(x>>i)&1,r=(y>>j)&1;
                int m=(i<n && j<n?d[i+1][j+1]+(l!=r):100);
                int a=i<n?1+d[i+1][j]:100, b=j<n?1+d[i][j+1]:100;
                d[i][j]=min({m,a,b});
                op[i][j]=m==d[i][j]?2*(l!=r)+l:a==d[i][j]?4+l:6+r;
            }
            Node t; int i=0,j=0,comp=0; int sums[32]{};
            while(i<n || j<n){
                int a=op[i][j]^comp;
                Key packed=t.pack();
                if(Node(packed).pack()!=packed)fail("arm decoding");
                U k=rawtype(t,a);
                for(int h=0;h<32;h++)sums[h]+=feature(k&255,supports[h])+feature((k>>8)&255,supports[h]);
                Node u;
                if(!advance_col(t,a,u))fail("rejected a canonical word");
                comp^=u.normalize(); t=u;
                i+=first[a]>=0; j+=second[a]>=0;
            }
            for(int h=0;h<32;h++){
                int direct=0;
                for(int v:{x,y}) for(int r=bit_width(unsigned(supports[h]))-1;r<n;r++){
                    int sign=1;
                    for(int b=0;b<=6;b++)if(((supports[h]>>b)&1) && ((v>>(r-b))&1))sign=-sign;
                    direct+=sign;
                }
                if(sums[h]!=direct)fail("Walsh mismatch");
            }
            ++checked;
        }
        cout<<"length "<<n<<" words "<<checked-before<<endl;
    }
}
// Deterministic discovery order, parallel offers, single-writer deduplication.
// When the next batch is generated, every vertex of smaller index is immutable.
template<class T> static void flush_to(ofstream& f, vector<T>& v){
    f.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(T));
    if(!f)fail("CSR stream");
    v.clear();
}
struct Offer{Key value;U dest,type;};
struct BatchRow{Offer e[8];int count;};
int main(int argc,char**argv){
    if(argc!=2)fail("use 'test' or a fresh directory");
    if(string(argv[1])=="test"){test_words();return 0;}
    if(!filesystem::create_directory(argv[1]))fail("existing directory");
    filesystem::current_path(argv[1]);
    ofstream off("row64.bin",ios::binary),adj("to.bin",ios::binary),lab("symbols.bin",ios::binary);
    constexpr U HT=1u<<31, stop=HT/4*3, batch=1u<<16;
    vector<Key> slots(HT),words;
    words.reserve(stop);
    vector<BatchRow> buf(batch);
    vector<int> ids(1<<18,-1);
    vector<U> dict,targets;
    vector<Key> starts;
    vector<uint16_t> types;
    U maxdeg=0;
    Key arc=0;
    auto clock=chrono::steady_clock::now();
    auto lookup=[&](Key z,bool insert)->U{
        const Key h=mix(z);
        U pos=U(h)&(HT-1);
        while(true){
            Key s=slots[pos];
            if(!s){
                if(!insert)return UINT32_MAX;
                if(words.size()==stop)fail("state capacity");
                words.push_back(z);
                slots[pos]=(h&0xffffffff00000000ull)|words.size();
                return U(words.size()-1);
            }
            if(((s^h)>>32)==0 && words[U(s)-1]==z)return U(s)-1;
            pos=(pos+1)&(HT-1);
        }
    };
    lookup(Node().pack(),true);
    U begin=0,mark=5000000;
    while(begin<words.size()){
        const U size=min(U(words.size())-begin,batch);
        #pragma omp parallel for schedule(static)
        for(U t=0;t<size;t++){
            Node state(words[begin+t]);
            if(state.pack()!=words[begin+t])fail("decoding");
            auto& row=buf[t];row.count=0;
            for(int a=0;a<8;a++){
                Node z;if(!advance_col(state,a,z))continue;z.normalize();
                auto& e=row.e[row.count++];
                e.value=z.pack(); e.type=rawtype(state,a);
                __builtin_prefetch(&slots[U(mix(e.value))&(HT-1)],0,1);
            }
            for(int j=0;j<row.count;j++)row.e[j].dest=lookup(row.e[j].value,false);
        }
        for(U t=0;t<size;t++){
            if(t+16<size){
                const auto& z=buf[t+16];
                for(int j=0;j<z.count;j++)if(z.e[j].dest==UINT32_MAX)
                    __builtin_prefetch(&slots[U(mix(z.e[j].value))&(HT-1)],1,1);
            }
            auto& row=buf[t];
            starts.push_back(arc);arc+=row.count;
            maxdeg=max(maxdeg,U(row.count));
            for(int j=0;j<row.count;j++){
                auto& e=row.e[j];
                targets.push_back(e.dest==UINT32_MAX?lookup(e.value,true):e.dest);
                int& id=ids[e.type];
                if(id<0){
                    if(dict.size()>=65536)fail("symbol capacity");
                    id=int(dict.size());dict.push_back(e.type);
                }
                types.push_back(uint16_t(id));
            }
        }
        flush_to(off,starts);flush_to(adj,targets);flush_to(lab,types);
        begin+=size;
        if(begin>=mark){
            cout<<"rows "<<begin<<" discovered "<<words.size()<<" arcs "<<arc
              <<" types "<<dict.size()<<" elapsed "<<chrono::duration<double>(chrono::steady_clock::now()-clock).count()<<endl;
            mark+=10000000;
        }
    }
    starts.push_back(arc);flush_to(off,starts);
    off.close();adj.close();lab.close();if(!off||!adj||!lab)fail("flush");
    dump("keys.bin",dict);
    dump("states.bin",words);
    cout<<"states "<<words.size()<<" edges "<<arc<<" keys "<<dict.size()<<" maximum degree "<<maxdeg<<endl;
    cout<<"PASS complete"<<endl;
}
