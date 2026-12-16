// Literal alignment fragments for W=5. This does not import the constructor.
// The immutable inputs are little-endian files described in README.md.
#include "io.h"
#include <numeric>
using Counts=array<U64,8>;
constexpr int W=5;
constexpr int starts[]={0,0,3,7,11,16}, widths[]={0,3,4,4,5,5};
constexpr U32 cap(int r){return (1u<<widths[r])-1;}
constexpr U32 tail(int n){return (1u<<n)-1;}
// Consume one or both bits. Missing bit is -1. Priority is diagonal, D, I.
struct Column {
    int bit[2],op; // op 0 match, 1 mismatch, 2 deletion, 3 insertion
    explicit Column(int a):bit{a%2,a%2},op(a/2){
        if(op==1)bit[1]=1-bit[1];
        if(op>=2)bit[3-op]=-1;
    }
    int take(int side)const{return bit[side]!=-1;}
};
struct Witness{
    int difference,sign; // uncompleted cost of alternative minus cost of prefix
};
struct Lane {
    int n,gaps,latest;
    Witness q[6];
    void read(U32 a,U32 b,U32 index,Counts& high){ // a stores 5-bit count, b stores capped 4
        n=(a>>26)&7;gaps=a>>29;latest=(a>>21)&31;
        if(n>W||gaps>n||latest>int(tail(n)))bad("history and pending length",index);
        if(a-(n==5?1u<<26:0)!=b)bad("history caps do not match",index);
        int last=-1;
        for(int r=1;r<=W;r++){
            int z=(a>>starts[r])&cap(r);
            bool active=gaps<r&&r<=n;
            if((z!=int(cap(r)))!=active)bad("missing or extra witness",index,r);
            if(!active)continue;
            int score=(z+1)/2;
            if(score>2*r||z<last)bad("score or closure",index,r);
            last=z;
            high[r]=max(high[r],U64(score));
            q[r]={score-r,(z%2)?-1:1};
        }
    }
    int window(int h,int newbit)const{
        if(newbit<0)return 0;
        int v=1;
        for(int i=min(h,n)-1;i>=0;--i)v=2*v+((latest>>i)&1);
        return 2*v+newbit;
    }
};
struct State {
    Lane s[2];
    void read(U64 a,U64 b,U32 index,Counts& high) {
        for(int k=0;k<2;k++)s[k].read(U32(a>>(32*k)),U32(b>>(32*k)),index,high);
        if(s[0].gaps&&s[1].gaps)bad("both arms pending",index);
        int first=s[0].n?0:1;
        if(s[first].latest&1)bad("unnormalized state",index);
        if((s[first].n==0)!=(index==0))bad("invalid root",index);
    }
    U32 key(int h,const Column& c) const {
        return ((c.op*128+s[0].window(h,c.bit[0]))*128+s[1].window(h,c.bit[1]));
    }
};
// Explicitly generate every local fragment before pending clearing.
// A pair is (completed cost, tie direction). lexicographic minimum at each slot.
struct Trial {
    const State& old;
    Column c;
    pair<int,int> slots[2][6];int pending[2]{};
    int reason=0;
    Trial(const State& source,int a):old(source),c(a){
        for(auto& l:slots)fill(begin(l),end(l),pair{99,1});
    }
    // Start from lag q on side s. Append same-arm gaps, opposite-arm
    // gaps, then an optional diagonal. Derive both endpoint offsets.
    void path(int s,int q,Witness w,int same,int opposite,int diag){
        int r=q+c.take(s)-same-diag;
        int p=c.take(1-s)-opposite-diag;
        int relative=w.difference+same+opposite-int(c.op!=0);
        if(diag){
            // After our prefix of gaps the diagonal reads the bit just
            // before the residual length r. The other bit is the fresh one.
            int shift=r-c.take(s);
            int x=shift<0?c.bit[s]:(old.s[s].latest>>shift)&1;
            relative+=x!=c.bit[1-s];
        }
        if(r<0||p<0||(r&&p)||r+p>W)bad("impossible local endpoint");
        int lag=r+p,side=p?1-s:s;
        int completed=relative+lag;
        if(completed<0)reason|=1;
        if(completed==0 && w.sign<0)reason|=2;
        // Try every allowed number of trailing gaps, including zero.
        for(int j=lag;j>=1;--j){
            pair<int,int> z{relative+(lag-j)+j,w.sign};
            if(z<slots[side][j])slots[side][j]=z;
        }
    }
    int run(){
        if(c.op<2){
            for(int s=0;s<2;s++){
                const auto& a=old.s[s];
                path(s,0,{0,+1},0,1,0); // fresh origin
                for(int q=1;q<=a.gaps;q++){
                    path(s,q,{-q,-1},0,0,1); // pending, diagonal first
                    if(q<W)path(s,q,{-q,s==1?-1:+1},0,1,0);
                }
                for(int q=a.gaps+1;q<=a.n;q++){
                    for(int skipped=0;skipped<=q;skipped++)
                        path(s,q,a.q[q],skipped,0,1);
                    if(q<W)path(s,q,a.q[q],0,1,0);
                    path(s,q,a.q[q],q+1,0,0); // cross the corner
                }
            }
        }else{
            int e=c.op-2;
            if(old.s[1-e].gaps)return 4; // adjacent opposite gaps
            pending[e]=min(W,1+old.s[e].gaps);
            for(int s=0;s<2;s++){
                const auto& a=old.s[s];
                for(int q=a.gaps+1;q<=a.n;q++){
                    if(s==e)path(s,q,a.q[q],int(q==W),0,0);
                    else{
                        path(s,q,a.q[q],0,1,0);
                        for(int skipped=0;skipped<q;skipped++)
                            path(s,q,a.q[q],skipped,0,1);
                    }
                }
            }
        }
        return reason;
    }
    int compare(U64 dest,U32 row,int label) const{
        int orient=c.take(0)?c.bit[0]:(old.s[0].n?old.s[0].latest&1:c.bit[1]);
        for(int s=0;s<2;s++){
            U32 part=U32(dest>>(32*s));
            int n=min(W,old.s[s].n+c.take(s));
            int bits=(c.take(s)?2*old.s[s].latest+c.bit[s]:old.s[s].latest)&tail(n);
            if(orient)bits^=tail(n);
            if(int(part>>29)!=pending[s]||int((part>>26)&7)!=n||int((part>>21)&31)!=bits)
                bad("destination history/run",row,label);
            for(int j=1;j<=W;j++){
                auto [score,earlier]=slots[s][j];
                U32 expected=cap(j);
                if(j>pending[s]&&j<=n){
                    if(score>2*j||score<0||(!score&&earlier<0))bad("candidate field",row,label);
                    expected=2*score-int(earlier<0);
                }
                if(j>n&&score!=99)bad("orphan candidate",row,label);
                if(((part>>starts[j])&cap(j))!=expected)bad("destination witness",row,label);
            }
        }
        return orient;
    }
};

// The optional digest is the host constructor's published H=4 row convention.
// It is checked separately from the state, label and multiplicity comparisons.
U32 monomial4(U32 key){
    U32 value=key/16384;
    for(unsigned mask:{3u,5u,9u,15u,17u,23u,27u,29u}){
        int digit=2;
        for(unsigned u:{(key/128)%128,key%128}){
            int sign=1;
            if(u < (1u<<bit_width(mask)))sign=0;
            for(unsigned j=0;j<5;j++)if((mask&u)&(1u<<j))sign=-sign;
            digit+=sign;
        }
        value=value*5+digit;
    }
    return value;
}
U64 fold_digest(U64 previous,U32 endpoint,U32 code){
    U64 u=previous^(U64(endpoint)*(1u<<24)+code);
    u^=u>>30;u*=UINT64_C(0xbf58476d1ce4e5b9);
    u^=u>>27;u*=UINT64_C(0x94d049bb133111eb);
    u^=u>>31;return u;
}
struct Ledger {
    Counts accepted{},reason{},flips{},runs{},maxima{};
    array<U64,9> degree{};
    void merge(const Ledger& x){
        for(int i=0;i<8;i++){
            accepted[i]+=x.accepted[i];reason[i]+=x.reason[i];
            flips[i]+=x.flips[i];runs[i]+=x.runs[i];maxima[i]=max(maxima[i],x.maxima[i]);
        }
        for(int i=0;i<9;i++)degree[i]+=x.degree[i];
    }
};
void check_dictionary(const Sparse& g){
    vector<int> seen(65536);
    for(size_t i=0;i<g.key.n;i++){
        U32 k=g.key[i];
        if(k>=65536||seen[k]++)bad("invalid or duplicate key",i);
    }
    size_t used=0;
    for(size_t j=0;j<g.m;j++){
        if(g.tag[j]>used)bad("type discovery",j);
        if(g.tag[j]==used)used++;
    }
    if(used!=g.key.n)bad("unused type");
}
int main(int argc,char**argv) {
    if(argc<3||argc>4)bad("usage: routes BASE EXTENDED [badto|badtag|badcount|badpending]");
    Path a=argv[1],b=argv[2];
    Sparse shortgraph(a),g(b);
    File<U64> S4(a/"states.bin"),S5(b/"states.bin"),R4(a/"receipt.bin"),R5(b/"receipt.bin");
    string fault=argc==4?argv[3]:"none";
    if(fault!="none"&&fault!="badtag"&&fault!="badto"&&fault!="badcount"&&fault!="badpending")bad("unknown mode");
    if(S5.n!=g.n||S4.n!=S5.n||shortgraph.n!=g.n||shortgraph.m!=g.m)bad("graph shape");
    for(auto file:{&R4,&R5})if(file->n!=g.n+2||(*file)[g.n]!=g.n||(*file)[g.n+1]!=g.m)bad("receipt shape");
    if(fault=="none"){
        check_dictionary(shortgraph);check_dictionary(g);
        U32 discovered=1;
        for(U32 i=0;i<g.n;i++){
            if(i>=discovered)bad("unreachable row",i);
            for(U32 j=g.row[i];j<g.row[i+1];j++){
                U32 v=g.to[j];if(v>discovered)bad("discovery order",j);
                if(v==discovered)++discovered;
            }
        }
        if(discovered!=g.n)bad("unreachable state");
        vector<U64> keys(S5.data,S5.data+S5.n);
        sort(keys.begin(),keys.end());
        if(adjacent_find(keys.begin(),keys.end())!=keys.end())bad("duplicate state");
        cerr<<"Distinct states and discovery order checked\n";
    }
    vector<U32> legacy;
    for(size_t k=0;k<shortgraph.key.n;k++)legacy.push_back(monomial4(shortgraph.key[k]));
    Ledger total;
    #pragma omp parallel
    {
        Ledger stats;
        #pragma omp for schedule(static)
        for(U32 i=0;i<g.n;i++){
            State node;
            node.read(S5[i],S4[i],i,stats.maxima);
            ++stats.runs[node.s[0].gaps+node.s[1].gaps];
            U32 j=g.row[i],end=g.row[i+1];
            ++stats.degree[end-j];
            if(shortgraph.row[i]!=j||shortgraph.row[i+1]!=end)bad("row boundaries",i);
            U64 rowhash=0;
            for(int a=0;a<8;a++){
                Trial test(node,a);
                int r=test.run();
                ++stats.reason[r];
                if(r)continue;
                if(i==0&&a==1&&fault=="badcount")continue;
                if(j>=end)bad("missing edge",i,a);
                U32 v=g.to[j];
                if(v!=shortgraph.to[j])bad("topology mismatch",i,a);
                if(i==0&&a==0&&fault=="badto")v=0;
                if(i==0&&a==4&&fault=="badpending")test.pending[0]=0;
                int changed=test.compare(S5[v],i,a);
                U32 raw4=node.key(4,test.c),raw5=node.key(5,test.c);
                if(i==0&&a==0&&fault=="badtag")raw5^=1;
                if(raw4!=shortgraph.key[shortgraph.tag[j]]||raw5!=g.key[g.tag[j]])bad("edge key",i,a);
                rowhash=fold_digest(rowhash,v,legacy[shortgraph.tag[j]]);
                ++stats.accepted[a];stats.flips[a]+=changed;++j;
            }
            if(j!=end)bad("unexpected edge",i);
            if(rowhash!=R4[i]||rowhash!=R5[i])bad("receipt row",i);
            if(i%5000000==0)cerr<<"checked row "<<i<<endl;
        }
        #pragma omp critical
        total.merge(stats);
    }
    if(fault!="none")bad("undetected control");
    if(accumulate(total.accepted.begin(),total.accepted.end(),U64(0))!=g.m ||
        accumulate(total.reason.begin(),total.reason.end(),U64(0))!=8*g.n)bad("count");
    cout<<"{\"representatives\":"<<g.n<<",\"lifted_states\":"<<2*g.n-1<<",\"attempted_letters\":"<<8*g.n
        <<",\"accepted_edges\":"<<g.m<<",\"raw_keys\":["<<shortgraph.key.n<<","<<g.key.n<<"]";
    cout<<",\"letter_accepted\":";jsonlist(total.accepted);
    cout<<",\"letter_complemented\":";jsonlist(total.flips);
    cout<<",\"degree_frequency\":";jsonlist(total.degree);
    cout<<",\"run_frequency\":";jsonlist(total.runs);
    cout<<",\"status_frequency\":";jsonlist(total.reason);
    cout<<",\"high_scores\":";jsonlist(array{total.maxima[1],total.maxima[2],total.maxima[3],total.maxima[4],total.maxima[5]});
    cout<<"}\n";
}
