// Independent integer test of a fixed vector. Optional full construction check.
// Products use base 2^30 accumulation. No floating point or 128-bit integers.
#include "io.h"
constexpr U64 B=1ull<<30,M=B-1,L=1ull<<60;
struct Sum {
    // Four limbs little-endian. Each of x,y may have a high digit exactly B
    // when the integer is 2^60. At most eight products with x<=2^50.
    U64 a[4]{};
    void add(U64 x,U64 y){
        U64 s=x&M,t=x>>30,u=y&M,v=y>>30;
        a[0]+=s*u; a[1]+=s*v+t*u; a[2]+=t*v;
    }
    void finish(){
        a[1]+=a[0]>>30;a[0]&=M;
        a[2]+=a[1]>>30;a[1]&=M;
        a[3]=a[2]>>30;a[2]&=M;
    }
    U64 update(unsigned b)const{
        int k=b/30,tail=30-b%30;
        U64 z=a[3];
        for(int j=2;j>k;--j){
            if(z>((L-1)>>30))bad("potential quotient overflow");
            z=z*B+a[j];
        }
        if(z>((L-1)>>tail))bad("potential overflow");
        return 1+(z<<tail)+(a[k]>>(30-tail));
    }
    bool less(const Sum& d) const{
        for(int j=3;j>=0;--j)if(a[j]!=d.a[j])return a[j]<d.a[j];
        return false;
    }
    bool minus(const Sum& d){
        U64 borrow=0;
        for(int j=0;j<4;++j){
            U64 rhs=borrow+d.a[j];
            borrow=a[j]<rhs;
            a[j]=a[j]+borrow*B-rhs;
        }
        return !borrow&&(a[0]|a[1]|a[2]|a[3]);
    }
    // Return normalized high-to-low digits of this sum times y for comparison.
    array<U64,6> product(U64 y)const{
        array<U64,6> ans{};
        for(int j=0;j<4;j++){
            ans[5-j]+=a[j]*(y&M);
            ans[4-j]+=a[j]*(y>>30);
        }
        for(int i=5;i;i--){ans[i-1]+=ans[i]>>30;ans[i]&=M;}
        return ans;
    }
};
struct Candidate {
    U32 index=UINT32_MAX; Sum delta; U64 value=1;
    bool precedes(const Candidate& b,bool normalized)const{
        if(index==UINT32_MAX)return false;
        if(b.index==UINT32_MAX)return true;
        if(normalized){
            auto x=delta.product(b.value),y=b.delta.product(value);
            if(x!=y)return x<y;
        }else{
            if(delta.less(b.delta))return true;
            if(b.delta.less(delta))return false;
        }
        return index<b.index;
    }
    void put()const{
        cout<<"{\"row\":"<<index<<",\"V\":"<<value<<",\"slack_le30\":";
        jsonlist(delta.a);cout<<"}";
    }
};
int main(int argc,char**argv){
    if(argc<3||argc>5)bad("usage: integer GRAPH SOLUTION [replay [checkpoint]|badroot]");
    string action=argc==3?"check":argv[3];
    if(action!="check"&&action!="badroot"&&action!="replay")bad("argument");
    Sparse graph(argv[1]); Path s=argv[2];
    File<U64> U(s/"weights.bin"),V(s/"potential.bin");
    int b,steps;U64 seed;ifstream settings(s/"settings.txt");
    if(!(settings>>b>>seed>>steps)||b<1||b>50||steps<0||steps>100000||!seed||seed>L)bad("settings");
    U64 Q=1ull<<b;
    if(U.n!=graph.key.n||V.n!=graph.n)bad("array length");
    for(size_t k=0;k<U.n;k++)if(!U[k]||U[k]>=Q)bad("weight",k);
    U64 vlo=L,vhi=0;
    for(size_t i=0;i<V.n;i++){
        vlo=min(vlo,V[i]);vhi=max(vhi,V[i]);
    }
    if(!vlo||vhi>L)bad("potential range");
    auto apply=[&](U32 i,const U64* v){
        Sum z;
        // Reverse within each row to preserve each edge, including parallels.
        for(U32 j=graph.row[i+1];j>graph.row[i];){
            --j; z.add(U[graph.tag[j]],v[graph.to[j]]);
        }
        z.finish();return z;
    };
    Candidate minimum,worst;
    U64 weak=0;
    #pragma omp parallel reduction(+:weak)
    {
        Candidate low,frac;
        #pragma omp for schedule(static)
        for(U32 i=0;i<graph.n;i++){
            U64 vi=(i==0&&action=="badroot")?1:V[i];
            Sum gap,norm;gap.add(Q,vi);gap.finish();norm.add(1,vi);norm.finish();
            if(!gap.minus(apply(i,V.data)))bad("nonpositive slack",i);
            weak+=gap.less(norm);
            Candidate c{i,gap,vi};
            if(c.precedes(low,false))low=c;
            if(c.precedes(frac,true))frac=c;
        }
        #pragma omp critical
        {
            if(low.precedes(minimum,false))minimum=low;
            if(frac.precedes(worst,true))worst=frac;
        }
    }
    vector<U64> roots;
    int checkpoint=argc==5?stoi(argv[4]):0;
    if(checkpoint && (action!="replay"||checkpoint<1||checkpoint>=steps))bad("checkpoint");
    U64 badrows=0,earliest=UINT32_MAX,prior=0,after=0;
    Sum badsum;
    if(action=="replay"){
        vector<U64>x(V.n,seed),y(V.n);
        for(int step=1;step<=steps;step++){
            #pragma omp parallel for schedule(static)
            for(U32 i=0;i<graph.n;i++)y[i]=apply(i,x.data()).update(b);
            if(checkpoint && step==checkpoint+1){
                // 1+floor(sum/Q)>V precisely when the desired strict inequality fails.
                for(U32 i=0;i<graph.n;i++)if(y[i]>x[i]){
                    if(!badrows){earliest=i;prior=x[i];after=y[i];badsum=apply(i,x.data());}
                    ++badrows;
                }
                cerr<<"step="<<checkpoint<<" nonpositive rows="<<badrows<<endl;
            }
            swap(x,y);
            if(step%20==0||step==steps){
                roots.push_back(x[0]);cerr<<"b="<<b<<" step="<<step<<" root="<<x[0]<<endl;
            }
        }
        for(U32 i=0;i<graph.n;i++)if(x[i]!=V[i])bad("replayed vector",i);
    }
    cout<<"{\"rows\":"<<V.n<<",\"edges\":"<<graph.m<<",\"b\":"<<b
        <<",\"potential_min\":"<<vlo<<",\"potential_max\":"<<vhi<<",\"strict_rows\":"<<V.n
        <<",\"slack_below_V\":"<<weak<<",\"minimum_slack\":";minimum.put();
    cout<<",\"minimum_ratio\":";worst.put();
    cout<<",\"replayed_steps\":"<<(action=="replay"?steps:0)<<",\"roots_each_20_or_last\":";
    jsonlist(roots);
    if(checkpoint){
        cout<<",\"checkpoint\":"<<checkpoint<<",\"nonpositive_rows\":"<<badrows;
        if(badrows){
            cout<<",\"first_nonpositive_row\":"<<earliest<<",\"V_before\":"<<prior<<",\"V_after\":"<<after
                <<",\"nonpositive_row_sum_le30\":";jsonlist(badsum.a);
        }
    }
    cout<<"}\n";
}
