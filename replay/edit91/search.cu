// Search only. The certificate is recomputed on the CPU using exact integers.
extern "C" __global__ void mv(int n, const unsigned *r,const unsigned *dst,
 const unsigned short *symbol,const double* __restrict__ w,
 const double* __restrict__ v,double *out){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    double a=0;
    for(unsigned j=r[i];j<r[i+1];++j) a+=w[symbol[j]]*v[dst[j]];
    out[i]=a;
}
extern "C" __global__ void dual(int n, const unsigned *r,const unsigned *dst,
 const unsigned short *symbol,const double* __restrict__ w,
 const double* __restrict__ v,double *out){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n || v[i]==0.0)return;
    for(unsigned j=r[i];j<r[i+1];++j)atomicAdd(out+dst[j],w[symbol[j]]*v[i]);
}
extern "C" __global__ void gradient(int n,const unsigned *r,const unsigned *dst,
 const unsigned short *symbol,const double *left,const double *right,double *out){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n || left[i]==0.0)return;
    unsigned base=(blockIdx.x&127)*8192;
    double x=left[i];
    atomicAdd(out+base+8191,x*right[i]);
    for(unsigned j=r[i];j<r[i+1];++j)atomicAdd(out+base+symbol[j],x*right[dst[j]]);
}
extern "C" __global__ void rescale(int n,double *a,double *b,double p,double q){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    a[i]*=p;b[i]*=q;
}
