// Search a new noise realization. Data and errors stay at their observing
// times. Use the same donor for PSF and SAP and never cross a quarter.
__device__ unsigned scramble(unsigned x) {
    x ^= x >> 16; x *= 0x7feb352du;
    x ^= x >> 15; x *= 0x846ca68bu;
    return x ^ (x >> 16);
}

extern "C" __global__ void donors(
    const int *bounds, int n, unsigned seed, int blocks, int *index) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    int start = bounds[i*2], size = bounds[i*2+1], local = i - start;
    unsigned key = scramble(seed ^ scramble(start));
    if (blocks) {
        key = scramble(key ^ scramble(local/48));
        local %= 48;
    }
    index[i] = start + (key % size + local) % size;
}

// Match the proposal search's 24 coarse peaks and grid neighborhoods. The
// maximum over overlapping neighborhoods is invariant to duplicate periods.
extern "C" __global__ void refine_grid(
    float *power, const double *periods, const int *indices, const double *grid,
    int length, int n, int halfwidth, const double *scale, double *fine) {
    int t = threadIdx.x;
    __shared__ int best[256];
    __shared__ float score[256];
    for (int round=0; round<24; ++round) {
        int ix = 0;
        float peak = -1;
        for (int j=t; j<n; j+=256) {
            float x = (float)((double)power[j] * scale[0]);
            if (x>peak) {ix=j; peak=x;}
        }
        best[t]=ix; score[t]=peak;
        __syncthreads();
        for (int stride=128;stride;stride/=2) {
            if (t<stride) {
                int b=t+stride;
                if (score[b]>score[t] || (score[b]==score[t] && best[b]<best[t])) {
                    best[t]=best[b]; score[t]=score[b];
                }
            }
            __syncthreads();
        }
        int winner = best[0];
        __syncthreads();
        double p = periods[winner];
        int width = 2*halfwidth+1;
        for(int j=t;j<width;j+=256) {
            int i = min(length-1,max(0,indices[winner]-halfwidth+j));
            fine[round*width+j]=grid[i];
        }
        for (int j=t; j<n; j+=256)
            if (periods[j]>=p*.997 && periods[j]<p*1.003) power[j]=0;
        __syncthreads();
    }
}
