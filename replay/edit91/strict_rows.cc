// CPU reference for the uncompressed CSR, independent of the optional
// compressed-index CUDA implementation. Requires a little-endian platform.
// A row has at most eight terms strictly below 2^110.
#include <algorithm>
#include <bit>
#include <chrono>
#include <filesystem>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <stdexcept>
using namespace std;
using K=uint64_t;
using X=__uint128_t;
using U=uint32_t;
using Path=filesystem::path;
static_assert(endian::native==endian::little);
static void need(bool t,const char* msg){if(!t)throw runtime_error(msg);}
static string show(X n){
    string r;do{r+=char('0'+n%10);n/=10;}while(n);
    reverse(r.begin(),r.end());return r;
}
template<class T> static vector<T> read_vec(Path p){
    auto n=filesystem::file_size(p);
    need(n>0 && n%sizeof(T)==0,"alignment");
    vector<T> a(n/sizeof(T));
    ifstream f(p,ios::binary);
    f.read((char*)a.data(),n);
    need(f && f.peek()==EOF,"exact read");
    return a;
}
template<class T> static void readblock(ifstream& f,vector<T>& v,K k){
    v.resize(k);if(k)f.read((char*)v.data(),sizeof(T)*k);
    need(bool(f),"short block");
}
int main(int argc,char**argv){
    if(argc!=3 && argc!=4)throw runtime_error("GRAPH SETTINGS [V.bin]");
    const Path root=argv[1],cfg=argv[2];
    int bits=0,k=0;K start=0;
    ifstream settings(cfg/"settings.txt");settings>>bits>>start>>k;
    need(settings && bits>0 && bits<=50 && start>0 && start<=1ull<<60 && k>0 && k<=6000,"settings");
    auto weights=read_vec<K>(cfg/"weights.bin");
    need(*min_element(weights.begin(),weights.end())>0 && *max_element(weights.begin(),weights.end())<(K(1)<<bits),"weights");
    const K n=filesystem::file_size(root/"row64.bin")/8-1;
    const K arcs=filesystem::file_size(root/"symbols.bin")/2;
    need(n>0 && n<=UINT32_MAX && filesystem::file_size(root/"row64.bin")==8*(n+1),"rows");
    need(arcs>0 && arcs<=8*n && filesystem::file_size(root/"to.bin")==arcs*4 &&
        filesystem::file_size(root/"symbols.bin")==arcs*2,"arc size");
    vector<K> v;
    if(argc==4){
        v=read_vec<K>(argv[3]);
        need(v.size()==n && *min_element(v.begin(),v.end())>0 && *max_element(v.begin(),v.end())<=(K(1)<<60),"potential");
    }else{
        auto r=read_vec<K>(root/"row64.bin");
        auto j=read_vec<U>(root/"to.bin");auto s=read_vec<uint16_t>(root/"symbols.bin");
        need(r[0]==0 && r[n]==arcs,"first and last");
        for(K i=0;i<n;i++)need(r[i+1]>=r[i] && r[i+1]-r[i]<=8,"degree");
        need(*max_element(j.begin(),j.end())<n && *max_element(s.begin(),s.end())<weights.size(),"index");
        v.assign(n,start);vector<K> w(n);
        for(int h=1;h<=k;h++){
            int fail=0;
            #pragma omp parallel for reduction(|:fail) schedule(static)
            for(K i=0;i<n;i++){
                X sum=0;
                for(K p=r[i];p<r[i+1];p++)sum+=X(weights[s[p]])*v[j[p]];
                X a=(sum>>bits)+1;
                if(a>(K(1)<<60))fail=1;
                w[i]=K(a);
            }
            need(!fail,"iterate overflow");
            swap(v,w);
            if(h%20==0 || h==k)cout<<"iteration "<<h<<" root "<<v[0]<<endl;
        }
    }
    ifstream pos(root/"row64.bin",ios::binary),to(root/"to.bin",ios::binary),symbols(root/"symbols.bin",ios::binary);
    K last=~K(0);pos.read((char*)&last,8);need(last==0,"row zero");
    vector<K> end;vector<U> j;vector<uint16_t> c;
    vector<X> sums;
    K errors=0,small=0,nmin=0,rmin=0,low=~K(0);
    X gap=~X(0),ratio=0;
    const K block=1ull<<21;
    for(K lo=0;lo<n;lo+=block){
        K count=min(block,n-lo);
        readblock(pos,end,count);
        need(end.back()>=last && end.back()<=arcs && end.back()-last<=count*8,"bad end");
        readblock(to,j,end.back()-last);readblock(symbols,c,end.back()-last);
        sums.resize(count);
        int bad=0;
        #pragma omp parallel for reduction(|:bad) schedule(static)
        for(K i=0;i<count;i++){
            K a=i?end[i-1]:last,b=end[i];X sum=0;
            if(b<a || b-a>8 || a<last || b>end.back()){bad=1;continue;}
            for(K e=a-last;e<b-last;e++){
                if(c[e]>=weights.size() || j[e]>=n){bad=1;break;}
                sum+=X(weights[c[e]])*v[j[e]];
            }
            sums[i]=sum;
        }
        need(!bad,"bad graph entry");
        for(K i=0;i<count;i++){
            K index=i+lo;
            X rhs=X(v[index])<<bits;
            if(rhs<=sums[i]){
                if(!errors)cout<<"first failure "<<index<<" excess "<<show(sums[i]-rhs)<<endl;
                errors++;continue;
            }
            X d=rhs-sums[i];
            small+=(d<v[index]);
            if(d<gap){gap=d;nmin=index;}
            K q=K((d<<12)/v[index]);
            if(q<low){low=q;rmin=index;ratio=d;}
        }
        last=end.back();
        if(!(lo%(block*64)))cout<<"checked "<<lo+count<<endl;
    }
    need(last==arcs,"missing tail");
    cout<<"rows "<<n<<" edges "<<arcs<<" failed "<<errors<<" slack_less_than_V "<<small<<endl;
    if(errors)return 1;
    cout<<"minimum "<<show(gap)<<" row "<<nmin<<" V "<<v[nmin]<<" max "<<*max_element(v.begin(),v.end())<<endl;
    cout<<"floor_min_4096_slack_over_V "<<low<<" row "<<rmin<<" slack "<<show(ratio)<<" V "<<v[rmin]<<endl;
    if(argc==3){
        Path name=cfg/"generated.bin";
        need(!filesystem::exists(name),"output exists");
        ofstream o(name,ios::binary);o.write((char*)v.data(),v.size()*8);o.close();need(bool(o),"write");
    }
    cout<<"PASS strict inequalities"<<endl;
}
