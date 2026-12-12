// A block owns one period. Build a weighted histogram and its inclusive scan,
// then test every cyclic placement at six durations. AstroPy re-fits on raw times.
#ifdef FIXED_HISTOGRAM
// Quantized signed terms are summed modulo 2^64. The host bounds every
// prefix and window by 2^61. Convert back to signed before floating arithmetic.
using Bin=unsigned long long;
__device__ float value(Bin a){return float((long long)a);}
#else
using Bin=float;
__device__ float value(Bin a){return a;}
#endif
extern "C" __global__ void fold(const double *times, const Bin *depth,
    const Bin *weight, const double *period, float *best, int n) {
    constexpr int B = 1024;
    __shared__ Bin y[B],w[B];
    __shared__ float s[256];
    int lane=threadIdx.x;
    double p=period[blockIdx.x];
    for(int i=lane;i<B;i+=256) y[i]=w[i]=0;
    __syncthreads();
    for(int i=lane;i<n;i+=256){
        double phase=times[i]/p;
        int bin=int((phase-floor(phase))*B)&(B-1);
        atomicAdd(&y[bin],depth[i]);
        atomicAdd(&w[bin],weight[i]);
    }
    __syncthreads();
    for(int stride=1;stride<B;stride*=2){
        for(int k=lane;k<B/2;k+=256){
            int base=(k/stride)*stride*2+stride;
            int j=base+k%stride;
            y[j]+=y[base-1];w[j]+=w[base-1];
        }
        __syncthreads();
    }
    float durations[6]={.05f,.08f,.11f,.15f,.21f,.29f};
    float high=0, W=value(w[B-1]), Y=value(y[B-1]);
    for(int i=lane;i<B;i+=256){
        for(int d=0;d<6;d++){
            if(durations[d]>p*.15)continue;
            int j=i+max(1,__double2int_rn(durations[d]*B/p));
            float u=value(w[j&(B-1)]-w[i]+(j>=B?w[B-1]:0));
            float v=value(y[j&(B-1)]-y[i]+(j>=B?y[B-1]:0));
            if(u>0 && u<W)high=fmaxf(high,(v-u*Y/W)*rsqrtf(u*(1-u/W)));
        }
    }
    s[lane]=high;
    __syncthreads();
    for(int j=128;j;j>>=1){
        if(lane<j)s[lane]=fmaxf(s[lane],s[lane+j]);
        __syncthreads();
    }
    if(!lane) best[blockIdx.x]=s[0];
}
