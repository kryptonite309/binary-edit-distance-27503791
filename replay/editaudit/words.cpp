// All independent binary strings including the empty string and unequal lengths.
// Prefix DP orders the entire operation transcript. Enumerate accepted paths too.
#include "io.h"
#include <functional>
using Mark=array<int,16>;
constexpr int masks[16]={3,5,9,15,17,23,27,29,33,39,43,45,51,53,57,63};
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
struct Type {int a;Mark mark{};};
vector<Type> tags(const Sparse& graph,int h){
    vector<Type> result;
    for(size_t i=0;i<graph.key.n;i++){
        unsigned k=graph.key[i],op=k/16384,x=(k/128)%128,y=k%128;
        if(op>3||!((x|y)>=2)||(x==0)!=(op==3)||(y==0)!=(op==2))bad("key",i);
        Type item;item.a=2*op+((x?x:y)%2);
        for(unsigned v:{x,y})if(v){
            if(length(v)>h+1)bad("history",i);
            for(int j=0;j<(h==4?8:16);j++){
                if(length(v)<int(bit_width(unsigned(masks[j]))))continue;
                item.mark[j]+=popcount(v&masks[j])%2?-1:1;
            }
        }
        result.push_back(item);
    }
    return result;
}
int main(int argc,char**argv){
    if(argc<3||argc>5)bad("usage: words BASE EXTENDED [limit [missing|spin]]");
    unsigned n=argc>3?stoul(argv[3]):10;
    if(n<5||n>11)bad("limit outside 5..11");
    string mode=argc==5?argv[4]:"none";
    if(mode!="missing"&&mode!="spin"&&mode!="none")bad("unknown word control");
    Sparse g4(argv[1]),g5(argv[2]);
    if(g4.n!=g5.n||g4.m!=g5.m)bad("shape");
    auto a4=tags(g4,4),a5=tags(g5,5);
    const unsigned size=1u<<(n+1),small=1u<<6;
    vector<U64> dp(size*size,UINT64_MAX),brute(small*small,UINT64_MAX);
    vector<uint8_t> hit(size*size);
    vector<Mark> direct(size);
    // Compare complete operation tuples at each endpoint. Each predecessor
    // has smaller consumed length and a strictly smaller delimiter-coded integer.
    dp[size+1]=0;
    for(unsigned x=1;x<size;x++){
        string literal=letters(x);
        for(int j=0;j<16;j++)for(int k=0;k<(int)literal.size();k++){
            int spin=1;
            for(int offset=0;offset<=5;offset++)if((1<<offset)&masks[j]){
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
    U64 accepted=0,extra=0,suboptimal=0,extra_small=0,equal=0,canonical=0;
    unsigned bestlen=UINT32_MAX,bestx=0,besty=0;U64 bestword=0;
    auto walk=[&](auto&& self,U32 state,unsigned x,unsigned y,U64 path,int balance,const Mark& mark)->void{
        ++accepted;
        if(balance!=length(x)-length(y))bad("gap conservation",x,y);
        for(int j=0;j<16;j++)if(mark[j]!=direct[x][j]+direct[y][j])bad("direct string mark",x,y);
        U64 optimum=dp[x*size+y];
        if(path<optimum)bad("lower than optimum",x,y);
        if(path==optimum){
            if(hit[x*size+y]++)bad("canonical path duplicated",x,y);
            ++canonical;
            equal+=length(x)==length(y);
        }else{
            ++extra;
            suboptimal+=(path>>costpos)>(optimum>>costpos);
            extra_small+=x<small&&y<small;
            unsigned count=length(x)+length(y);
            if(count<bestlen){bestlen=count;bestword=path;bestx=x;besty=y;}
        }
        if(g4.row[state]!=g5.row[state]||g4.row[state+1]!=g5.row[state+1])bad("word boundary",state);
        int flipped=x>1?x%2:(y>1?y%2:0);
        for(U32 j=g5.row[state];j<g5.row[state+1];j++){
            auto& p=a4[g4.tag[j]];auto& q=a5[g5.tag[j]];
            if(p.a!=q.a||g4.to[j]!=g5.to[j]||!std::equal(p.mark.begin(),p.mark.begin()+8,q.mark.begin()))
                bad("history versions disagree",state);
            if(state==0&&q.a==1&&mode=="missing")continue;
            int a=q.a^flipped;
            unsigned xx=left(x,a),yy=right(y,a);
            if(xx>=size||yy>=size)continue;
            Mark next=mark;
            for(int h=0;h<16;h++)next[h]+=q.mark[h];
            if(mode=="spin"&&q.mark[15])next[15]-=q.mark[15];
            self(self,g5.to[j],xx,yy,successor(path,a),balance+int(a/2==2)-int(a/2==3),next);
        }
    };
    walk(walk,0,1,1,0,0,Mark{});
    for(unsigned x=1;x<size;x++)for(unsigned y=1;y<size;y++)
        if(hit[x*size+y]!=1)bad("canonical path missing",x,y);
    if(mode!="none")bad("undetected control");
    cout<<"{\"max_each_length\":"<<n<<",\"all_transcripts_through_five\":"<<transcripts
        <<",\"brute_pairs\":"<<(small-1)*(small-1)<<",\"accepted_paths\":"<<accepted
        <<",\"canonical_pairs\":"<<canonical<<",\"equal_length_pairs\":"<<equal
        <<",\"extra_accepted\":"<<extra<<",\"strictly_higher_cost\":"<<suboptimal
        <<",\"extra_through_five\":"<<extra_small;
    if(extra){
        U64 opt=dp[bestx*size+besty];
        cout<<",\"shortest_extra\":{\"x\":\""<<letters(bestx)<<"\",\"y\":\""<<letters(besty)
            <<"\",\"alternative\":\""<<spell(bestword)<<"\",\"optimum\":\""<<spell(opt)
            <<"\",\"costs\":["<<(bestword>>costpos)<<","<<(opt>>costpos)<<"]}";
    }
    cout<<"}\n";
}
