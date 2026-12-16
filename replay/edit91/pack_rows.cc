// A lossless row format for the full two-arm graph.
// The reference CPU checker uses the original CSR, never these accelerators.
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
#include <stdexcept>
#include <filesystem>
using namespace std;
using U=uint32_t;
using Q=uint64_t;
using Path=filesystem::path;
static_assert(endian::native==endian::little);
static void need(bool ok,const char* why){if(!ok)throw runtime_error(why);}
template<class T> static void block(ifstream& s,vector<T>& dest,Q n){
    dest.resize(n);
    s.read((char*)dest.data(),n*sizeof(T));need(bool(s),"read");
}
template<class T> static void dump(const Path& p,const vector<T>& dest){
    ofstream f(p,ios::binary);
    f.write((const char*)dest.data(),dest.size()*sizeof(T));f.close();need(bool(f),"write");
}
static U win(U arm){
    U mem=(arm>>18)&63, n=(arm>>24)&7;
    need(n<=6 && mem<(1u<<n),"window range");
    return (1u<<n)|mem;
}
static U label(U x, U y, U a){
    U xcode=a>=6?0:(2*x+(a&1));
    U ycode=a>=4 && a<6?0:(2*y+((a&1)^(a/2==1)));
    return ((a/2)<<16)|(xcode<<8)|ycode;
}
int main(int argc,char**argv){
    if(argc!=3)throw runtime_error("graph out");
    Path dir=argv[1],out=argv[2];need(filesystem::create_directory(out),"new folder");
    Q n=filesystem::file_size(dir/"states.bin")/8,e=filesystem::file_size(dir/"symbols.bin")/2;
    need(n && n<(Q(1)<<31) && e && e<=(Q(1)<<34),"size");
    need(filesystem::file_size(dir/"row64.bin")==8*(n+1) && filesystem::file_size(dir/"to.bin")==4*e,"csr");
    ifstream a(dir/"states.bin",ios::binary),b(dir/"row64.bin",ios::binary),c(dir/"symbols.bin",ios::binary),
             d(dir/"keys.bin",ios::binary);
    vector<U> keys,words;
    vector<Q> starts,states,rows;
    vector<uint16_t> types;
    block(d,keys,filesystem::file_size(dir/"keys.bin")/4);
    vector<U> map(1<<18,UINT32_MAX);
    for(U j=0;j<keys.size();j++){
        need(keys[j]<map.size() && map[keys[j]]==UINT32_MAX,"duplicate symbol");
        map[keys[j]]=j;
    }
    Q current=~Q(0);
    b.read((char*)&current,8);need(!current,"first offset");
    ofstream dst(out/"packed.bin",ios::binary);
    Q tally=0;
    for(Q lo=0;lo<n;lo+=1u<<22){
        Q k=min<Q>(1u<<22,n-lo);
        block(a,states,k);block(b,rows,k);
        need(rows.back()<=e && rows.back()>=current,"range");
        block(c,types,rows.back()-current);
        words.resize(k);
        Q tile=current;
        for(Q j=0;j<k;j++){
            Q z=states[j];U x=win(U(z)),y=win(U(z>>32)),m=0;
            Q start=j?rows[j-1]:current;
            if((j&31)==0){tile=start;starts.push_back(start);}
            need(start>=current && start<=rows[j] && rows[j]<=rows.back() && rows[j]-start<=8 && start-tile<=248,"bad row");
            for(Q edge=start;edge<rows[j];edge++){
                U id=types[edge-current];need(id<keys.size(),"symbol");U key=keys[id];
                U act=(key>>16)*2+(((key>>16)==3?key:key>>8)&1);
                need(act<8 && (1u<<act)>m && label(x,y,act)==key,"successor mismatch");
                m|=1u<<act;
            }
            words[j]=m|(x<<8)|(y<<15)|(U(start-tile)<<22);
            tally+=popcount(m);
        }
        dst.write((const char*)words.data(),4*k);need(bool(dst),"packed");
        current=rows.back();
        if(lo%(1u<<27)==0)cout<<"rows "<<lo+k<<" edges "<<current<<endl;
    }
    need(tally==e && current==e,"complete");
    dst.close();need(bool(dst),"done");starts.push_back(e);
    dump(out/"group.bin",starts);
    dump(out/"map.bin",map);
    cout<<"PASS "<<n<<" "<<e<<endl;
}
