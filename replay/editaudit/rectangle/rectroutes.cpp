// Asymmetric lag limits with five-feature-history bits on each side.
// Uses the geometric route audit of ../routes.cpp, extended to six lags.
#include "../io.h"
#include <numeric>
using Counts=array<U64,8>;
constexpr int W=6;
int limit[2]={6,5};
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
    Witness q[7];
    void read(U32 a,int side,U32 index,Counts& scores,Counts& differences){
        gaps=a>>27;
        int count=(a>>24)&7;latest=(a>>18)&63;
        n=(((a>>15)&7)!=7||gaps==6)?6:count;
        if(n>limit[side]||count!=min(5,n)||gaps>n||latest>int(tail(n)))bad("history",index);
        int prior=0;
        for(int r=1;r<=6;r++){
            int digit=(a>>(3*(r-1)))&7;
            ++differences[digit];
            bool active=gaps<r&&r<=n;
            if((digit!=7)!=active)bad("missing or extra witness",index,r);
            if(!active)continue;
            if(digit>5||(r==gaps+1&&digit>4))bad("difference bound",index,r);
            prior+=digit;
            int score=(prior+1)/2;
            if(score>2*r)bad("completed cost",index,r);
            scores[r]=max(scores[r],U64(score));
            q[r]={score-r,(prior%2)?-1:1};
        }
    }
    int window(int bit)const{
        if(bit<0)return 0;
        int v=1;
        for(int i=min(5,n)-1;i>=0;--i)v=2*v+((latest>>i)&1);
        return 2*v+bit;
    }
};
struct State {
    Lane s[2];
    void read(U64 a,U32 index,Counts (&high)[2],Counts (&deltas)[2]) {
        for(int k=0;k<2;k++)s[k].read(U32(a>>(32*k)),k,index,high[k],deltas[k]);
        if(s[0].gaps&&s[1].gaps)bad("both arms pending",index);
        int first=s[0].n?0:1;
        if(s[first].latest&1)bad("unnormalized state",index);
        if((s[first].n==0)!=(index==0))bad("invalid root",index);
    }
    U32 key(const Column& c) const {
        return ((c.op*128+s[0].window(c.bit[0]))*128+s[1].window(c.bit[1]));
    }
};
// Explicitly generate every local fragment before pending clearing.
// A pair is (completed cost, tie direction). lexicographic minimum at each slot.
struct Trial {
    const State& old;
    Column c;
    pair<int,int> slots[2][7];int pending[2]{};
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
        if(r<0||p<0||(r&&p)||r+p>limit[p?1-s:s])bad("impossible local endpoint");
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
                    if(q<limit[s])path(s,q,{-q,s==1?-1:+1},0,1,0);
                }
                for(int q=a.gaps+1;q<=a.n;q++){
                    for(int skipped=0;skipped<=q;skipped++)
                        path(s,q,a.q[q],skipped,0,1);
                    if(q<limit[s])path(s,q,a.q[q],0,1,0);
                    path(s,q,a.q[q],q+1,0,0); // cross the corner
                }
            }
        }else{
            int e=c.op-2;
            if(old.s[1-e].gaps)return 4; // adjacent opposite gaps
            pending[e]=min(limit[e],1+old.s[e].gaps);
            for(int s=0;s<2;s++){
                const auto& a=old.s[s];
                for(int q=a.gaps+1;q<=a.n;q++){
                    if(s==e)path(s,q,a.q[q],int(q==limit[s]),0,0);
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
            int n=min(limit[s],old.s[s].n+c.take(s));
            int bits=(c.take(s)?2*old.s[s].latest+c.bit[s]:old.s[s].latest)&tail(n);
            if(orient)bits^=tail(n);
            if(int(part>>27)!=pending[s]||int((part>>24)&7)!=min(n,5)||int((part>>18)&63)!=bits)
                bad("destination history/run",row,label);
            int cumulative=0;
            for(int j=1;j<=W;j++){
                auto [score,earlier]=slots[s][j];
                int digit=(part>>(3*(j-1)))&7;
                if(j>pending[s]&&j<=n){
                    cumulative+=digit;
                    if(digit==7||score>2*j||score<0||(!score&&earlier<0))bad("candidate field",row,label);
                    if(cumulative!=2*score-int(earlier<0))bad("destination witness",row,label);
                }else if(digit!=7)bad("uncleared slot",row,label);
                if(j>n&&score!=99)bad("orphan candidate",row,label);
            }
        }
        return orient;
    }
};
U64 fold_digest(U64 previous,U32 endpoint,U32 code){
    U64 u=previous^(U64(endpoint)*(1u<<16)+code);
    u^=u>>30;u*=UINT64_C(0xbf58476d1ce4e5b9);
    u^=u>>27;u*=UINT64_C(0x94d049bb133111eb);
    u^=u>>31;return u;
}
struct Ledger {
    Counts accepted{},reason{},flips{},runs{},maxima[2]{},deltas[2]{};
    array<U64,9> degree{};
    void merge(const Ledger& x){
        for(int i=0;i<8;i++){
            accepted[i]+=x.accepted[i];reason[i]+=x.reason[i];
            flips[i]+=x.flips[i];runs[i]+=x.runs[i];for(int j=0;j<2;j++){maxima[j][i]=max(maxima[j][i],x.maxima[j][i]);deltas[j][i]+=x.deltas[j][i];}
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
    if(argc<4||argc>5)bad("usage: rectroutes GRAPH WX WY [badflip|badweight|badcap]");
    Path p=argv[1];limit[0]=stoi(argv[2]);limit[1]=stoi(argv[3]);
    for(int s=0;s<2;s++)if(limit[s]<5||limit[s]>6)bad("limits");
    Sparse g(p);
    File<U64> S(p/"states.bin"),R(p/"receipt.bin");
    string fault=argc==5?argv[4]:"none";
    if(fault!="none"&&fault!="badflip"&&fault!="badweight"&&fault!="badcap")bad("unknown mode");
    if(S.n!=g.n||R.n!=g.n+2||R[g.n]!=g.n||R[g.n+1]!=g.m)bad("graph or receipt shape");
    if(fault=="badcap")limit[0]=11-limit[0];
    if(fault=="none"){
        check_dictionary(g);
        U32 discovered=1;
        for(U32 i=0;i<g.n;i++){
            if(i>=discovered)bad("unreachable row",i);
            for(U32 j=g.row[i];j<g.row[i+1];j++){
                U32 v=g.to[j];if(v>discovered)bad("discovery order",j);
                if(v==discovered)++discovered;
            }
        }
        if(discovered!=g.n)bad("unreachable state");
        vector<U64> keys(S.data,S.data+S.n);
        sort(keys.begin(),keys.end());
        if(adjacent_find(keys.begin(),keys.end())!=keys.end())bad("duplicate state");
        cerr<<"Distinct states and discovery order checked\n";
    }
    Ledger total;
    #pragma omp parallel
    {
        Ledger stats;
        #pragma omp for schedule(static)
        for(U32 i=0;i<g.n;i++){
            State node;
            node.read(S[i],i,stats.maxima,stats.deltas);
            ++stats.runs[node.s[0].gaps+node.s[1].gaps];
            U32 j=g.row[i],end=g.row[i+1];
            ++stats.degree[end-j];
            U64 rowhash=0;
            for(int a=0;a<8;a++){
                Trial test(node,a);
                int r=test.run();
                ++stats.reason[r];
                if(r)continue;
                if(j>=end)bad("missing edge",i,a);
                U32 v=g.to[j];
                U64 z=S[v];
                if(i==0&&a==1&&fault=="badflip")z^=U64(1)<<18;
                int changed=test.compare(z,i,a);
                U32 code=node.key(test.c);
                if(i==0&&a==0&&fault=="badweight")code^=1;
                if(code!=g.key[g.tag[j]])bad("edge key",i,a);
                rowhash=fold_digest(rowhash,v,code);
                ++stats.accepted[a];stats.flips[a]+=changed;++j;
            }
            if(j!=end)bad("unexpected edge",i);
            if(rowhash!=R[i])bad("receipt row",i);
            if(i%20000000==0)cerr<<"checked row "<<i<<endl;
        }
        #pragma omp critical
        total.merge(stats);
    }
    if(fault!="none")bad("undetected control");
    if(accumulate(total.accepted.begin(),total.accepted.end(),U64(0))!=g.m ||
        accumulate(total.reason.begin(),total.reason.end(),U64(0))!=8*g.n)bad("count");
    cout<<"{\"caps\":["<<limit[0]<<","<<limit[1]<<"],\"representatives\":"<<g.n<<",\"lifted_states\":"<<2*g.n-1
        <<",\"attempted_letters\":"<<8*g.n<<",\"accepted_edges\":"<<g.m<<",\"raw_keys\":"<<g.key.n;
    cout<<",\"letter_accepted\":";jsonlist(total.accepted);
    cout<<",\"letter_complemented\":";jsonlist(total.flips);
    cout<<",\"degree_frequency\":";jsonlist(total.degree);
    cout<<",\"run_frequency\":";jsonlist(total.runs);
    cout<<",\"status_frequency\":";jsonlist(total.reason);
    for(int k=0;k<2;k++){
        cout<<",\"score_by_lag_"<<k<<"\":";jsonlist(total.maxima[k]);
        cout<<",\"digit_frequencies_"<<k<<"\":";jsonlist(total.deltas[k]);
    }
    cout<<"}\n";
}
