// Exhaustive prefix truth, canonical gap-block condition and separate X/Y spins.
#include "../io.h"
#include <sys/resource.h>
using Mark=array<int,32>;
constexpr int masks[32]={3,5,9,15,17,23,27,29,33,39,43,45,51,53,57,63,
                        65,71,75,77,83,85,89,95,99,101,105,111,113,119,123,125};
constexpr int costpos=56;
int length(unsigned x){return int(bit_width(x))-1;} // leading one delimiter
U64 append(U64 rank,int op,int fee){
    // Base-four digits 1=diagonal, 2=D, 3=I. Store length in the low byte.
    int shift=54-2*int(rank&255);
    if(shift<8)bad("operation word too long");
    return rank+(U64(fee)<<costpos)+(U64(op)<<shift)+1;
}
U64 successor(U64 rank,int a){return append(rank,a<4?1:(a<6?2:3),a>=2);}
unsigned left(unsigned x,int a){return a>=6?x:2*x+(a&1);}
unsigned right(unsigned y,int a){return a==4||a==5?y:2*y+((a&1)^(a==2||a==3));}
string letters(unsigned x){
    string z;
    while(x>1){z.push_back(char('0'+x%2));x/=2;}
    reverse(z.begin(),z.end());return z;
}
string spell(U64 rank){
    string z;
    for(unsigned i=0;i<(rank&255);i++)z.push_back("?MDI"[(rank>>(54-2*i))&3]);
    return z;
}
struct Type {int a;Mark marks[2]{};};
template<class Offset,int H> int examine(const Path& folder,unsigned n,string mode){
    constexpr int count=1<<(H-1),window=1<<(H+2);
    File<U32> dest(folder/"to.bin"),keys(folder/"keys.bin");
    File<uint16_t> tags(folder/"symbols.bin");
    File<Offset> rows(folder/(H==6?"row64.bin":"rows.bin"));
    if(rows.n<2||rows[0]||rows[rows.n-1]!=dest.n||dest.n!=tags.n)bad("shape");
    vector<Type> labels(keys.n);
    for(size_t i=0;i<keys.n;i++){
        int k=keys[i],op=k/window/window;
        unsigned z[2]={unsigned(k/window%window),unsigned(k%window)};
        if(op>3||!((z[0]|z[1])>=2)||(z[0]==0)!=(op==3)||(z[1]==0)!=(op==2))bad("key",i);
        auto& item=labels[i];
        item.a=2*op+((z[0]?z[0]:z[1])%2);
        for(int s=0;s<2;s++)if(z[s]){
            if(length(z[s])>H+1)bad("history",i);
            for(int j=0;j<count;j++){
                if(length(z[s])<int(bit_width(unsigned(masks[j]))))continue;
                item.marks[s][j]=popcount(z[s]&masks[j])%2?-1:1;
            }
        }
    }
    const unsigned size=1u<<(n+1),small=1u<<6;
    vector<U64> dp(size*size,UINT64_MAX),brute(small*small,UINT64_MAX);
    vector<uint8_t> hit(size*size);
    vector<Mark> direct(size);
    // Compare complete operation tuples at each endpoint. Each predecessor
    // has smaller consumed length and a strictly smaller delimiter-coded integer.
    dp[size+1]=0;
    for(unsigned x=1;x<size;x++){
        string literal=letters(x);
        for(int j=0;j<count;j++)for(int k=0;k<(int)literal.size();k++){
            int spin=1;
            for(int offset=0;offset<=H;offset++)if((1<<offset)&masks[j]){
                if(k<offset)spin=0;
                else if(literal[k-offset]=='1')spin=-spin;
            }
            direct[x][j]+=spin;
        }
        for(unsigned y=1;y<size;y++){
            U64& choice=dp[x*size+y];
            if(x>1&&y>1)choice=min(choice,append(dp[(x/2)*size+y/2],1,(x^y)&1));
            if(x>1)choice=min(choice,append(dp[(x/2)*size+y],2,1));
            if(y>1)choice=min(choice,append(dp[x*size+y/2],3,1));
        }
    }
    U64 transcripts=0;
    auto enumerate=[&](auto&& self,unsigned x,unsigned y,U64 path)->void{
        ++transcripts;
        U64& old=brute[x*small+y];old=min(old,path);
        for(int a=0;a<8;a++){
            auto xx=left(x,a),yy=right(y,a);
            if(xx<small&&yy<small)self(self,xx,yy,successor(path,a));
        }
    };
    enumerate(enumerate,1,1,0);
    for(unsigned x=1;x<small;x++)for(unsigned y=1;y<small;y++)
        if(brute[x*small+y]!=dp[x*size+y])bad("all-path truth disagrees with DP",x,y);
    U64 accepted=0,canonical=0,equal=0,invalid_block=0,gapped_diagonals=0;
    unsigned best=UINT32_MAX,bx=0,by=0;U64 bp=0;
    // Signed run is positive on deletions, negative on insertions.
    auto visit=[&](auto&& self,U32 state,unsigned x,unsigned y,U64 path,int run,bool valid)->void{
        ++accepted;
        U64 opt=dp[x*size+y];
        if(path<opt)bad("accepted below optimum",x,y);
        if(path==opt){
            if(!valid)bad("canonical gap condition",x,y);
            if(hit[x*size+y]++)bad("canonical twice",x,y);
            ++canonical;equal+=length(x)==length(y);
        }
        if(!valid){
            ++invalid_block;
            if(mode=="allblocks")bad("noncanonical block",x,y);
            unsigned l=length(x)+length(y);
            if(l<best){best=l;bx=x;by=y;bp=path;}
        }
        if(state>=rows.n-1)bad("endpoint index",state);
        U64 lo=rows[state],hi=rows[state+1];
        if(lo>hi||hi-lo>8||hi>tags.n)bad("row range",state);
        int flip=x>1?x%2:(y>1?y%2:0);
        for(U64 j=lo;j<hi;j++){
            if(tags[j]>=labels.size())bad("tag",j);
            auto& l=labels[tags[j]];
            if(mode=="lost"&&state==0&&l.a==1)continue;
            int a=l.a^flip;
            unsigned xx=left(x,a),yy=right(y,a);
            if(xx>=size||yy>=size)continue;
            for(int f=0;f<count;f++){
                int vx=l.marks[0][f],vy=l.marks[1][f];
                if(mode=="swap")swap(vx,vy);
                if(mode=="last"&&f==count-1)vx=0;
                if(direct[xx][f]-direct[x][f]!=vx||direct[yy][f]-direct[y][f]!=vy)
                    bad("separate marks",xx,yy);
            }
            int next=0;bool pass=valid;
            if(a<4&&run){
                bool ok=a<2;
                unsigned gapbits=run>0?x:y,other=(run>0?yy:xx)&1;
                for(int h=0;h<abs(run);h++)if(((gapbits>>h)&1)==other)ok=false;
                pass&=ok;
                if(successor(path,a)==dp[xx*size+yy])++gapped_diagonals;
            }
            if(a/2==2){pass&=run>=0;next=run+1;}
            if(a/2==3){pass&=run<=0;next=run-1;}
            self(self,dest[j],xx,yy,successor(path,a),next,pass);
        }
    };
    visit(visit,0,1,1,0,0,true);
    for(unsigned x=1;x<size;x++)for(unsigned y=1;y<size;y++)
        if(hit[x*size+y]!=1)bad("missing canonical",x,y);
    if(mode!="none")bad("undetected control");
    cout<<"{\"max_each_length\":"<<n<<",\"all_transcripts_through_five\":"<<transcripts
        <<",\"brute_pairs\":"<<(small-1)*(small-1)<<",\"accepted_paths\":"<<accepted
        <<",\"canonical_pairs\":"<<canonical<<",\"equal_length_pairs\":"<<equal
        <<",\"canonical_last_diagonal_after_gaps\":"<<gapped_diagonals
        <<",\"accepted_noncanonical_block_failures\":"<<invalid_block;
    if(invalid_block)cout<<",\"first_block_counterexample\":{\"X\":\""<<letters(bx)<<"\",\"Y\":\""
        <<letters(by)<<"\",\"accepted\":\""<<spell(bp)<<"\",\"optimum\":\""<<spell(dp[bx*size+by])<<"\"}";
    cout<<"}\n";
    struct rusage usage{};getrusage(RUSAGE_SELF,&usage);cerr<<"Word-check peak RSS in KiB "<<usage.ru_maxrss<<endl;
    return 0;
}
int main(int argc,char**argv){
    if(argc<3||argc>5)bad("usage: rectwords GRAPH H [limit [allblocks|lost|swap|last]]");
    int h=stoi(argv[2]);unsigned n=argc>=4?stoul(argv[3]):10;
    if(n<8||n>11)bad("limit must be 8..11");
    string mode=argc==5?argv[4]:"none";
    if(mode!="none"&&mode!="lost"&&mode!="swap"&&mode!="last"&&mode!="allblocks")bad("mode");
    if(h==5)return examine<U32,5>(argv[1],n,mode);
    if(h==6)return examine<U64,6>(argv[1],n,mode);
    bad("history cap");
}
