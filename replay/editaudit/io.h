// Read-only native little-endian arrays. C++20 and POSIX.
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <fcntl.h>
#include <sys/mman.h>
#include <unistd.h>
using namespace std;
using Path=filesystem::path;
using U64=uint64_t;
using U32=uint32_t;
static_assert(endian::native==endian::little);
[[noreturn]] inline void bad(const string& why,long long index=-1,int symbol=-1) {
    cerr<<"Audit failure: "<<why<<" at "<<index<<" letter "<<symbol<<'\n';
    exit(EXIT_FAILURE);
}
template<class T> struct File {
    size_t n; const T* data;
    explicit File(Path p){
        size_t bytes=filesystem::file_size(p);
        if(!bytes || bytes%sizeof(T))bad("size "+p.string());
        int f=open(p.c_str(),O_RDONLY);
        if(f<0)bad("open "+p.string());
        auto mem=mmap(nullptr,bytes,PROT_READ,MAP_PRIVATE,f,0);
        close(f);
        if(mem==MAP_FAILED)bad("map "+p.string());
        n=bytes/sizeof(T); data=static_cast<const T*>(mem);
    }
    File(const File&)=delete;
    File& operator=(const File&)=delete;
    ~File(){munmap(const_cast<T*>(data),n*sizeof(T));}
    const T& operator[](size_t i)const{return data[i];}
};
struct Sparse {
    File<U32> row,to,key; File<uint16_t> tag;
    size_t n,m;
    explicit Sparse(Path p):row(p/"rows.bin"),to(p/"to.bin"),key(p/"keys.bin"),tag(p/"symbols.bin"),n(row.n-1),m(to.n){
        if(n==0||n>=UINT32_MAX||m>=UINT32_MAX||row[0]!=0||row[n]!=m||tag.n!=m||key.n>65536)bad("sparse shape");
        for(size_t i=0;i<n;i++)if(row[i]>row[i+1]||row[i+1]-row[i]>8)bad("degree",i);
        for(size_t j=0;j<m;j++)if(to[j]>=n||tag[j]>=key.n)bad("edge index",j);
    }
};
template<class T> void jsonlist(const T& a){
    cout<<'[';bool first=true;
    for(auto i:a){if(!first)cout<<',';cout<<i;first=false;}
    cout<<']';
}
