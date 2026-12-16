// Streaming form for the square six-bit graph. Numerical search uses
// floating point. The separate certificate pass uses exact integers only.
typedef unsigned U;
typedef unsigned long long K;
struct Row {
    U mask,x,y,j;
    __device__ Row(U i,const U* meta,const K* group,K offset){
        U w=meta[i];mask=w&255u;
        x=(w>>8)&127u;y=(w>>15)&127u;
        j=U(group[i>>5]-offset)+(w>>22);
    }
    __device__ U next(){
        U a=__ffs(mask)-1;mask&=mask-1;
        U left=a>=6?0:2*x+(a&1u);
        U right=((a>>1)==2)?0:2*y+((a&1u)^((a>>1)==1));
        return ((a>>1)<<16)|(left<<8)|right;
    }
};
#define ARGS U lo,U hi,const U* __restrict__ meta,const K* __restrict__ group,K offset,const U* __restrict__ dst
#define BEGIN U i=lo+blockIdx.x*blockDim.x+threadIdx.x;if(i>=hi)return;Row row(i,meta,group,offset)
extern "C" __global__ void pairpass(ARGS,const float* price,const float* left,
 const float* right,float* newLeft,float* newRight){
    BEGIN;
    float result=0,alpha=left[i];
    while(row.mask){
        U key=row.next();U d=dst[row.j++];
        float v=price[key];
        if(alpha>0)atomicAdd(newLeft+d,v*alpha);
        result=fmaf(v,right[d],result);
    }
    newRight[i]=result;
}
extern "C" __global__ void observe(ARGS,const float* left,
 const float* right,double* counts){
    BEGIN;
    double value=left[i];
    if(value==0)return;
    atomicAdd(counts+262144u+(i&65535u),value*right[i]);
    while(row.mask){U k=row.next();atomicAdd(counts+k,value*right[dst[row.j++]]);}
}
extern "C" __global__ void strict(ARGS,int b,const K* weight,const K* v,K* out,U* bad){
    BEGIN;
    K l=0,h=0;
    while(row.mask){
        K a=weight[row.next()],z=v[dst[row.j++]];
        K u=l+a*z;
        h+=__umul64hi(a,z)+(u<l);
        l=u;
    }
    if(h>=(1ull<<(b-4))) atomicOr(bad,1u);
    K y=((h<<(64-b))|(l>>b))+1;
    if(!y||y>(1ull<<60))atomicOr(bad,2u);
    out[i]=y;
}
