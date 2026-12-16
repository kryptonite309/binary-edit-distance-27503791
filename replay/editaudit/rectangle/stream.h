// Bounded-memory sequential CSR reader for row64 graphs.
#pragma once
#include "../io.h"
#include <sys/resource.h>
inline long peak_rss_kib(){struct rusage usage{};getrusage(RUSAGE_SELF,&usage);return usage.ru_maxrss;}
template<class T> void read_items(ifstream& f,T* dst,size_t count){
    if(count)f.read(reinterpret_cast<char*>(dst),count*sizeof(T));
    if(!f)bad("truncated CSR stream");
}
struct Stream {
    Path dir;size_t n,m;File<U32> key;
    static constexpr U32 chunk=1u<<20;
    static size_t exact(Path p,size_t width){
        size_t bytes=filesystem::file_size(p);
        if(!bytes||bytes%width)bad("CSR file shape");
        return bytes/width;
    }
    explicit Stream(Path path):dir(path),n(exact(dir/"row64.bin",8)-1),
      m(exact(dir/"to.bin",4)),key(dir/"keys.bin"){
        if(!n||n>=UINT32_MAX||m>8*n||exact(dir/"symbols.bin",2)!=m||key.n>65536)bad("CSR sizes");
        vector<uint8_t> used(1<<18);
        for(size_t i=0;i<key.n;i++)if(key[i]>=used.size()||used[key[i]]++)bad("dictionary",i);
    }
    // Read every arc exactly once per pass. First-occurrence ordering implies
    // reachability by induction on the row index. Do not assume sorted endpoints.
    template<class Fn> void visit(Fn body,bool validate_discovery=true)const{
        ifstream rows(dir/"row64.bin",ios::binary),to(dir/"to.bin",ios::binary),tags(dir/"symbols.bin",ios::binary);
        vector<U64> off(chunk+1);vector<U32> dst(8*chunk);vector<uint16_t> tag(8*chunk);
        U64 base;read_items(rows,&base,1);
        if(base!=0)bad("nonzero CSR origin");
        U32 discovered=1;size_t classes=0;
        for(size_t start=0;start<n;start+=chunk){
            U32 count=U32(min<size_t>(chunk,n-start));off[0]=0;
            read_items(rows,&off[1],count);
            for(U32 t=1;t<=count;t++){
                if(off[t]<base||off[t]>m)bad("offset",start+t);
                off[t]-=base;
                if(off[t]<off[t-1]||off[t]-off[t-1]>8)bad("degree",start+t-1);
            }
            read_items(to,dst.data(),off[count]);read_items(tags,tag.data(),off[count]);
            for(U32 i=0;i<count;i++){
                if(validate_discovery&&start+i>=discovered)bad("undiscovered state",start+i);
                for(U64 j=off[i];j<off[i+1];j++){
                    if(dst[j]>=n||tag[j]>=key.n)bad("bad edge index",base+j);
                    if(validate_discovery){
                        if(dst[j]>discovered||tag[j]>classes)bad("discovery order",base+j);
                        discovered+=dst[j]==discovered;
                        classes+=tag[j]==classes;
                    }
                }
            }
            body(U32(start),count,off,dst,tag);
            base+=off[count];
            if(start%(chunk*64ull)==0)cerr<<"through "<<start+count<<" / "<<n<<" states\n";
        }
        if(m!=base||rows.peek()!=EOF||to.peek()!=EOF||tags.peek()!=EOF)bad("CSR tail");
        if(validate_discovery&&(discovered!=n||classes!=key.n))bad("incomplete discovery");
    }
};
// Equal entries map to the same bucket. Within each bucket, sort the full
// state words. No hash equality is used as an equality test. Each worker
// reserves at most 8 bytes times (n/8 + 1) plus vector overhead.
inline void distinct(const File<U64>& S) {
    U64 seen=0;
    #pragma omp parallel for reduction(+:seen) schedule(dynamic,1)
    for(unsigned bucket=0;bucket<16;bucket++){
        vector<U64> keys;
        keys.reserve(S.n/8+1);
        for(size_t i=0;i<S.n;i++){
            U64 x=S[i];
            if(((x*UINT64_C(11400714819323198485))>>60)==bucket){
                if(keys.size()>=S.n/8+1)bad("bucket capacity");
                keys.push_back(x);
            }
        }
        seen+=keys.size();
        sort(keys.begin(),keys.end());
        if(adjacent_find(keys.begin(),keys.end())!=keys.end())bad("duplicate state");
    }
    if(seen!=S.n)bad("bucket coverage");
}
