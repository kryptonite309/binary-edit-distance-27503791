// Optional exact generation of the deterministic potential vector.
// Each product is split at bit 64. At 8 outgoing arcs, 50-bit weights
// and 60-bit iterates the sum has fewer than 118 bits.
using D=unsigned long long;
extern "C" __global__ void step(int n,int b,const unsigned *r,
 const unsigned *dst,const unsigned short *symbol,const D *u,const D *v,
 D *out,unsigned *err){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    D l=0,h=0;
    for(unsigned j=r[i];j<r[i+1];j++){
        const D a=u[symbol[j]],t=v[dst[j]];
        D x=l+a*t;
        h+=__umul64hi(a,t)+(x<l);
        l=x;
    }
    if(h>=(1ull<<(b-4)))atomicOr(err,1u);
    D z=1+((h<<(64-b))|(l>>b));
    out[i]=z;
    if(!z||z>(1ull<<60))atomicOr(err,2u);
}
