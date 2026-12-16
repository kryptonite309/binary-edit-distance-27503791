// Rectangular edit alignment automaton. Based on Kawane's L frontier
// (Zenodo 25249430). Two arms may be truncated at different depths.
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
constexpr int W=6, H=5, inf=63;
#ifndef WX
#define WX 6
#endif
#ifndef WY
#define WY 5
#endif
static_assert(5<=WX && WX<=6 && 5<=WY && WY<=6);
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
constexpr int supports[]={3,5,9,15,17,23,27,29,33,39,43,45,51,53,57,63};
static int feature(int code,int subset){
    return bit_floor(unsigned(code))<=unsigned(subset)?0:1-2*int(popcount(unsigned((code ^ bit_floor(unsigned(code)))&subset))&1);
}
static U rawtype(const Node& n,int a){
    return (U(a/2)<<14)|(n.d[0].history(first[a])<<7)|n.d[1].history(second[a]);
}
// Standard SplitMix64 finalizer. Required for the published row checksums.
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
            Node t; int i=0,j=0,comp=0; int sums[16]{};
            while(i<n || j<n){
                int a=op[i][j]^comp;
                Key packed=t.pack();
                if(Node(packed).pack()!=packed)fail("arm decoding");
                U k=rawtype(t,a);
                for(int h=0;h<16;h++)sums[h]+=feature(k&127,supports[h])+feature((k>>7)&127,supports[h]);
                Node u;
                if(!advance_col(t,a,u))fail("rejected a canonical word");
                comp^=u.normalize(); t=u;
                i+=first[a]>=0; j+=second[a]>=0;
            }
            for(int h=0;h<16;h++){
                int direct=0;
                for(int v:{x,y}) for(int r=bit_width(unsigned(supports[h]))-1;r<n;r++){
                    int sign=1;
                    for(int b=0;b<=5;b++)if(((supports[h]>>b)&1) && ((v>>(r-b))&1))sign=-sign;
                    direct+=sign;
                }
                if(sums[h]!=direct)fail("Walsh mismatch");
            }
            ++checked;
        }
        cout<<"length "<<n<<" words "<<checked-before<<endl;
    }
}
int main(int argc,char**argv){
    if(argc!=2)fail("use 'test' or a fresh output directory");
    if(string(argv[1])=="test"){test_words();return 0;}
    if(!filesystem::create_directory(argv[1]))fail("existing directory");
    filesystem::current_path(argv[1]);
    constexpr U HT=1u<<29;
    vector<U> ht(HT),ends,targets;
    vector<Key> vertices,checksum;
    vector<uint16_t> types;
    vector<int> known(65536,-1);
    vector<U> dict;
    const size_t reserve=385000000;
    vertices.reserve(reserve); ends.reserve(reserve+1); checksum.reserve(reserve+2);
    targets.reserve(4*reserve); types.reserve(4*reserve);
    auto intern=[&](Key z)->U{
        U pos=U(mix(z))&(HT-1);
        for(;;pos=(pos+1)&(HT-1)){
            if(ht[pos]){
                if(vertices[ht[pos]-1]==z)return ht[pos]-1;
            }else{
                if(vertices.size()>=HT*3ull/4)fail("state capacity");
                vertices.push_back(z);
                ht[pos]=U(vertices.size());
                return ht[pos]-1;
            }
        }
    };
    intern(Node().pack());
    auto start=chrono::steady_clock::now();
    U high[W+1]{};
    for(U i=0;i<vertices.size();i++){
        Node n(vertices[i]); Key h=0;
        if(n.pack()!=vertices[i])fail("non-bijective packing");
        for(auto& s:n.d)for(int r=1;r<=W;r++)if(s.f[r]!=inf)high[r]=max(high[r],U((s.f[r]+1)/2));
        ends.push_back(U(targets.size()));
        for(int a=0;a<8;a++){
            Node to;
            if(!advance_col(n,a,to))continue;
            to.normalize();
            U dst=intern(to.pack());
            U raw=rawtype(n,a);
            if(known[raw]==-1){
                if(dict.size()>=65536)fail("symbol overflow");
                known[raw]=int(dict.size());dict.push_back(raw);
            }
            if(targets.size()>=UINT32_MAX)fail("edge overflow");
            targets.push_back(dst);
            types.push_back(uint16_t(known[raw]));
            h=mix(h^((Key(dst)<<16)|raw));
        }
        checksum.push_back(h);
        if((i+1)%5000000==0)cout<<"rows "<<i+1<<" queued "<<vertices.size()<<" arcs "<<targets.size()
            <<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;
    }
    ends.push_back(U(targets.size()));checksum.push_back(vertices.size());checksum.push_back(targets.size());
    cout<<"states "<<vertices.size()<<" edges "<<targets.size()<<" features "<<dict.size()<<" max";
    for(int r=1;r<=W;r++)cout<<" "<<high[r];
    cout<<endl;
    dump("rows.bin",ends);dump("to.bin",targets);dump("symbols.bin",types);
    dump("keys.bin",dict);dump("receipt.bin",checksum);
    dump("states.bin",vertices);
    cout<<"PASS complete"<<endl;
}
