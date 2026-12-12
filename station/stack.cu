// One reference pixel per thread. Retain the best velocity, requiring
// evidence in both halves and at least three positive exposures.
extern "C" __global__ void search(const float* image,const int* shifts,
 int n,int width,int margin,int num,float *out,int *idx){
 int j=blockIdx.x*blockDim.x+threadIdx.x;
 int x=j%width, y=j/width;
 if(y>=width)return;
 float best=0;
 int pick=-1;
 if(x>=margin && y>=margin && x<width-margin && y<width-margin){
   for(int v=0;v<num;++v){
    float left=0,right=0,hi=0;
    int count=0;
    for(int i=0;i<n;i++){
      float s=image[i*width*width+j+shifts[v*n+i]];
      float a=fminf(s,6.f);
      if(i<n/2)left+=a;else right+=a;
      hi=fmaxf(hi,a);
      count+=a>2.5f;
    }
    float sum=left+right;
    if(count>=max(3,n-1) && left>3.f && right>3.f && sum-hi>7.f && sum>best){best=sum;pick=v;}
   }
 }
 out[j]=best*rsqrtf(float(n));idx[j]=pick;
}
