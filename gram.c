// Upper triangle of C += sum_r x_r x_r' for rows x (single precision in, double out), in cache-sized tiles, 4-wide SIMD.
#include <wasm_simd128.h>
#define T 64
__attribute__((export_name("gram"))) void gram(const float*restrict X,int n,int m,double*restrict C){
  // X is channel-major: X[j*n + r], n a multiple of 4 (zero padded), so every entry of C is a dot product of two contiguous
  // runs. Products are summed in single precision over one short block of spectra and accumulated in double.
#define SUM(s) ((double)wasm_f32x4_extract_lane(s,0)+wasm_f32x4_extract_lane(s,1)+wasm_f32x4_extract_lane(s,2)+wasm_f32x4_extract_lane(s,3))
  for(int a0=0;a0<m;a0+=T) for(int b0=a0;b0<m;b0+=T){ int a1=a0+T<m?a0+T:m,b1=b0+T<m?b0+T:m;
    for(int a=a0;a<a1;a+=2){ int two=a+1<a1; const float*p=X+(long)a*n,*q=two?p+n:p;
      for(int b=b0>a?b0:a;b<b1;b+=2){ int tb=b+1<b1; const float*u=X+(long)b*n,*v=tb?u+n:u;
        v128_t s0=wasm_f32x4_splat(0),s1=s0,s2=s0,s3=s0;
        for(int r=0;r<n;r+=4){ v128_t P=wasm_v128_load(p+r),Q=wasm_v128_load(q+r),U=wasm_v128_load(u+r),V=wasm_v128_load(v+r);
          s0=wasm_f32x4_add(s0,wasm_f32x4_mul(P,U)); s1=wasm_f32x4_add(s1,wasm_f32x4_mul(P,V)); s2=wasm_f32x4_add(s2,wasm_f32x4_mul(Q,U)); s3=wasm_f32x4_add(s3,wasm_f32x4_mul(Q,V)); }
        C[(long)a*m+b]+=SUM(s0); if(tb) C[(long)a*m+b+1]+=SUM(s1); if(two){ C[(long)(a+1)*m+b]+=SUM(s2); if(tb) C[(long)(a+1)*m+b+1]+=SUM(s3); } } } } }

// The same sum in double precision throughout, 2-wide, for spectra with an extreme spread of intensity (a zero-loss peak)
__attribute__((export_name("gram64"))) void gram64(const double*restrict X,int n,int m,double*restrict C){
  // X is channel-major: X[j*n + r], so every entry of C is a dot product of two contiguous runs
  for(int a0=0;a0<m;a0+=T) for(int b0=a0;b0<m;b0+=T){ int a1=a0+T<m?a0+T:m,b1=b0+T<m?b0+T:m;
    for(int a=a0;a<a1;a+=2){ int two=a+1<a1; const double*p=X+(long)a*n,*q=two?p+n:p;
      int s=b0>a?b0:(a&~1); for(int b=s;b<b1;b+=2){ int tb=b+1<b1; const double*u=X+(long)b*n,*v=tb?u+n:u;
        v128_t s0=wasm_f64x2_splat(0),s1=s0,s2=s0,s3=s0; int r=0;
        for(;r+1<n;r+=2){ v128_t P=wasm_v128_load(p+r),Q=wasm_v128_load(q+r),U=wasm_v128_load(u+r),V=wasm_v128_load(v+r);
          s0=wasm_f64x2_add(s0,wasm_f64x2_mul(P,U)); s1=wasm_f64x2_add(s1,wasm_f64x2_mul(P,V)); s2=wasm_f64x2_add(s2,wasm_f64x2_mul(Q,U)); s3=wasm_f64x2_add(s3,wasm_f64x2_mul(Q,V)); }
        double d0=wasm_f64x2_extract_lane(s0,0)+wasm_f64x2_extract_lane(s0,1),d1=wasm_f64x2_extract_lane(s1,0)+wasm_f64x2_extract_lane(s1,1),d2=wasm_f64x2_extract_lane(s2,0)+wasm_f64x2_extract_lane(s2,1),d3=wasm_f64x2_extract_lane(s3,0)+wasm_f64x2_extract_lane(s3,1);
        for(;r<n;r++){ d0+=p[r]*u[r]; d1+=p[r]*v[r]; d2+=q[r]*u[r]; d3+=q[r]*v[r]; }
        C[(long)a*m+b]+=d0; if(tb) C[(long)a*m+b+1]+=d1; if(two){ C[(long)(a+1)*m+b]+=d2; if(tb) C[(long)(a+1)*m+b+1]+=d3; } } } } }

// y = A v for a full symmetric matrix, and the two vector operations of the Lanczos reorthogonalisation
__attribute__((export_name("mv"))) void mv(const double*restrict A,const double*restrict v,double*restrict y,int m){
  for(int i=0;i<m;i++){ const double*a=A+(long)i*m; v128_t s=wasm_f64x2_splat(0),t=s; int j=0; for(;j+3<m;j+=4){ s=wasm_f64x2_add(s,wasm_f64x2_mul(wasm_v128_load(a+j),wasm_v128_load(v+j))); t=wasm_f64x2_add(t,wasm_f64x2_mul(wasm_v128_load(a+j+2),wasm_v128_load(v+j+2))); } s=wasm_f64x2_add(s,t); double d=wasm_f64x2_extract_lane(s,0)+wasm_f64x2_extract_lane(s,1); for(;j<m;j++) d+=a[j]*v[j]; y[i]=d; } }
