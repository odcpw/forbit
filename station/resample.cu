// One block per realization. Cadence order, masks, and segment boundaries
// stay fixed. Noise moves only inside its own observing quarter.
__device__ unsigned mix(unsigned x) {
    x ^= x >> 16; x *= 0x7feb352du;
    x ^= x >> 15; x *= 0x846ca68bu;
    return x ^ (x >> 16);
}
extern "C" __global__ void resample(
    const double *z, const double *weights, const double *injection,
    const int *positions, int count, unsigned seed, int first, int trials,
    double *out) {
    // Row 0 is observed. Next N use circular shifts, final N moving blocks.
    int row = first + blockIdx.x;
    int thread = threadIdx.x;
    double sums[4] = {};
    for (int j = thread; j < count; j += 256) {
        int i = positions[4*j], start = positions[4*j+1];
        int size = positions[4*j+2], split = positions[4*j+3];
        int src = i;
        if (row) {
            unsigned key = mix(seed ^ mix(row)) ^ mix(start);
            int local = i - start;
            if (row > trials) {
                key ^= mix(local / 48);
                local %= 48;
            }
            src = start + (mix(key) % size + local) % size;
        }
        double v = weights[j] * z[src];
        sums[split] += v;
        sums[2+split] += v + injection[j];
    }
    __shared__ double tree[4][256];
    for (int k=0;k<4;k++) tree[k][thread] = sums[k];
    for (int stride=128;stride;stride/=2) {
        __syncthreads();
        if (thread < stride)
            for (int k=0;k<4;k++) tree[k][thread] += tree[k][thread+stride];
    }
    if (!thread)
        for (int k=0;k<4;k++) out[4*blockIdx.x+k] = tree[k][0];
}
