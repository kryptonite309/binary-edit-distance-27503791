// Every row is evaluated on integers. A finite matrix with row degrees at most
// eight, 50-bit arc weights and potentials at most 2^60 needs at most 118 bits.
#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>
using namespace std;
using K=uint64_t;
using X=__uint128_t;
using Path=filesystem::path;
static_assert(endian::native==endian::little);
static string show(X n){
    string s;
    do{s.push_back(char('0'+n%10));n/=10;}while(n);
    reverse(s.begin(),s.end());return s;
}
static void need(bool t,const char*msg){if(!t)throw runtime_error(msg);}
template<class T> static vector<T> read_vec(const Path& p){
    ifstream f(p,ios::binary);
    auto sz=filesystem::file_size(p);
    need(sz && sz%sizeof(T)==0,"unaligned payload");
    vector<T> a(sz/sizeof(T));
    f.read(reinterpret_cast<char*>(a.data()),sz);
    need(f && f.peek()==EOF,"short or changed input");
    return a;
}
int main(int argc,char**argv){
    if(argc!=3 && argc!=4) throw runtime_error("use GRAPH WEIGHTS [vector.bin]");
    Path dir=argv[1],out=argv[2];
    auto r=read_vec<uint32_t>(dir/"rows.bin"), to=read_vec<uint32_t>(dir/"to.bin");
    auto c=read_vec<uint16_t>(dir/"symbols.bin");auto u=read_vec<K>(out/"weights.bin");
    size_t n=r.size()-1;
    need(n && r.front()==0 && r.back()==to.size() && c.size()==to.size(),"invalid graph size");
    for(size_t i=0;i<n;i++)need(r[i+1]>=r[i] && r[i+1]-r[i]<=8,"degree");
    need(*max_element(to.begin(),to.end())<n && *max_element(c.begin(),c.end())<u.size(),"bad index");
    int b,steps; K init;
    ifstream f(out/"settings.txt");f>>b>>init>>steps;
    constexpr K limit=K(1)<<60;
    need(f && b>=1 && b<=50 && 0<init && init<=limit && steps>=0 && steps<100000,"settings");
    K beta=K(1)<<b;
    need(*min_element(u.begin(),u.end())>0 && *max_element(u.begin(),u.end())<beta,"weight");
    vector<K> V(n,init),next(n);
    auto mult=[&](size_t i){
        X value=0;
        for(uint32_t j=r[i];j<r[i+1];j++) value+=X(u[c[j]])*V[to[j]];
        return value;
    };
    auto start=chrono::steady_clock::now();
    if(argc==4){
        V=read_vec<K>(argv[3]);
        need(V.size()==n && *min_element(V.begin(),V.end()) && *max_element(V.begin(),V.end())<=limit,"potential");
    }else{
        for(int step=1;step<=steps;step++){
            int bad=0;
            #pragma omp parallel for reduction(|:bad) schedule(static)
            for(size_t i=0;i<n;i++){
                X v=(mult(i)>>b)+1;
                if(v>limit)bad|=1;
                next[i]=K(v);
            }
            need(!bad,"potential overflow");
            swap(V,next);
            if(step%20==0)cout<<"iteration "<<step<<" root "<<V[0]<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;
        }
    }
    size_t errors=0,weak=0,id=0,weak_id=0;
    X slack=~X(0),weak_slack=0;
    K rel=~K(0);
    // Bound min slack/V rounded down on a 2^12 scale, avoiding floating point.
    for(size_t i=0;i<n;i++){
        X a=mult(i),z=X(V[i])<<b;
        if(z<=a){++errors;continue;}
        X d=z-a;
        if(d<slack){slack=d;id=i;}
        if(d<V[i])++weak;
        K t=K((d<<12)/V[i]);
        if(t<rel){rel=t;weak_id=i;weak_slack=d;}
    }
    cout<<"rows "<<n<<" edges "<<to.size()<<" failed "<<errors<<" slack_less_than_V "<<weak<<endl;
    cout<<"minimum "<<show(slack)<<" row "<<id<<" V "<<V[id]<<" max "<<*max_element(V.begin(),V.end())<<endl;
    cout<<"floor_min_4096_slack_over_V "<<rel<<" row "<<weak_id<<" slack "<<show(weak_slack)<<" V "<<V[weak_id]<<endl;
    if(errors)return 1;
    if(argc==3){
        Path path=out/"potential.bin";
        need(!filesystem::exists(path),"vector already exists");
        ofstream dst(path,ios::binary);
        dst.write(reinterpret_cast<const char*>(V.data()),V.size()*sizeof(K));dst.close();
        need(bool(dst),"write");
    }
    cout<<"PASS strict inequalities"<<endl;
}
