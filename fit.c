// Inner loops of the per-pixel peak fits: line shapes with their derivatives, and the normal equations. Double precision, 2-wide SIMD.
// Every array holds an even number of channels; a padding channel has weight 0.
//   zig cc -target wasm32-freestanding -O3 -msimd128 -nostdlib -Wl,--no-entry -Wl,--import-memory -o fit.wasm fit.c
#include <wasm_simd128.h>
typedef v128_t V;
#define S(x) wasm_f64x2_splat(x)
#define L(p) wasm_v128_load(p)
#define W(p,v) wasm_v128_store(p,v)
#define add wasm_f64x2_add
#define sub wasm_f64x2_sub
#define mul wasm_f64x2_mul
#define dvd wasm_f64x2_div
#define sel wasm_v128_bitselect
#define EXPORT(n) __attribute__((export_name(#n)))
#define SUM(s) (wasm_f64x2_extract_lane(s,0)+wasm_f64x2_extract_lane(s,1))
static inline V vexp(V x){ // for x <= 0
  x=wasm_f64x2_max(x,S(-700)); V k=wasm_f64x2_nearest(mul(x,S(1.4426950408889634))), r=sub(sub(x,mul(k,S(6.93147180369123816490e-01))),mul(k,S(1.90821492927058770002e-10)));
  V p=S(1.0/39916800); const double c[]={1.0/3628800,1.0/362880,1.0/40320,1.0/5040,1.0/720,1.0/120,1.0/24,1.0/6,0.5,1,1}; for(int i=0;i<11;i++) p=add(mul(p,r),S(c[i]));
  V e=wasm_i64x2_shl(wasm_i64x2_add(add(k,S(6755399441055744.0)),wasm_i64x2_splat(1023)),52); return mul(p,e); }
static inline V vatan(V z){ V s=wasm_v128_and(z,S(-0.0)), x=wasm_f64x2_abs(z), b=wasm_f64x2_gt(x,S(2.414213562373095)), m=wasm_v128_andnot(wasm_f64x2_gt(x,S(0.66)),b);
  V num=sel(S(-1),sel(sub(x,S(1)),x,m),b), den=sel(x,sel(add(x,S(1)),S(1),m),b), y=sel(S(1.5707963267948966),sel(S(0.7853981633974483),S(0),m),b); x=dvd(num,den); V q=mul(x,x);
  V P=add(mul(add(mul(add(mul(add(mul(S(-8.750608600031904122785E-1),q),S(-1.615753718733365076637E1)),q),S(-7.500855792314704667340E1)),q),S(-1.228866684490136173410E2)),q),S(-6.485021904942025371773E1));
  V Q=add(mul(add(mul(add(mul(add(mul(add(q,S(2.485846490142306297962E1)),q),S(1.650270098316988542046E2)),q),S(4.328810604912902668951E2)),q),S(4.853903996359136964868E2)),q),S(1.945506571482613964425E2));
  return wasm_v128_or(add(y,add(x,mul(x,dvd(mul(q,P),Q)))),s); }
#define KLN 2.772588722239781
// adds the component to M and fills its derivatives J[0..]
EXPORT(shape) void shape(int type,int n,const double*E,const double*p,double*M,double**J){
  const double h=p[0],c=p[1],w=p[2]; const V H=S(h),C=S(c),one=S(1);
  if(type==0){ const V k=S(KLN/(w*w)),k2=S(2*KLN/(w*w)*h),iw=S(1/w); for(int i=0;i<n;i+=2){ V u=sub(L(E+i),C),g=vexp(wasm_f64x2_neg(mul(k,mul(u,u)))),d=mul(mul(k2,u),g); W(M+i,add(L(M+i),mul(H,g))); W(J[0]+i,g); W(J[1]+i,d); W(J[2]+i,mul(mul(d,u),iw)); } }
  else if(type==1){ const V q=S(w*w/4); for(int i=0;i<n;i+=2){ V u=sub(L(E+i),C),u2=mul(u,u),r=dvd(one,add(u2,q)),g=mul(q,r); W(M+i,add(L(M+i),mul(H,g))); W(J[0]+i,g); W(J[1]+i,mul(mul(S(2*h),u),mul(g,r))); W(J[2]+i,mul(S(h*w/2),mul(u2,mul(r,r)))); } }
  else if(type==2||type==4){ const double b=type==4?p[3]:w,m=type==4?p[4]:p[3]; const V m1=S(m),m0=S(1-m); for(int i=0;i<n;i+=2){ V u=sub(L(E+i),C),neg=wasm_f64x2_lt(u,S(0)),ww=type==4?sel(S(w),S(b),neg):S(w),iw=dvd(one,ww),k=mul(S(KLN),mul(iw,iw)),u2=mul(u,u),g=vexp(wasm_f64x2_neg(mul(k,u2))),q=mul(S(0.25),mul(ww,ww)),r=dvd(one,add(u2,q)),l=mul(q,r),v=add(mul(m1,l),mul(m0,g)),kg=mul(mul(S(2),mul(m0,k)),g);
      W(M+i,add(L(M+i),mul(H,v))); W(J[0]+i,v); W(J[1]+i,mul(H,mul(u,add(mul(S(2*m),mul(l,r)),kg)))); V dw=mul(H,mul(u2,add(mul(mul(S(m/2),ww),mul(r,r)),mul(kg,iw)))); V dm=mul(H,sub(l,g)); if(type==2){ W(J[2]+i,dw); W(J[3]+i,dm); } else { W(J[2]+i,wasm_v128_and(dw,neg)); W(J[3]+i,wasm_v128_andnot(dw,neg)); W(J[4]+i,dm); } } }
  else if(type==3){ const double k=p[3],ip=0.3183098861837907; const V z2=S(2/w); for(int i=0;i<n;i+=2){ V u=sub(L(E+i),C),z=mul(u,z2),s=add(S(0.5),mul(vatan(z),S(ip))),pos=wasm_f64x2_gt(u,S(0)),d=k!=0?sel(vexp(wasm_f64x2_min(S(0),mul(u,S(-k)))),one,pos):one,q=dvd(S(ip),add(one,mul(z,z))),sd=mul(s,d); W(M+i,add(L(M+i),mul(H,sd))); W(J[0]+i,sd); W(J[1]+i,mul(H,sub(wasm_v128_and(mul(sd,S(k)),pos),mul(z2,mul(q,d))))); W(J[2]+i,mul(S(-h/w),mul(mul(q,z),d))); W(J[3]+i,wasm_v128_and(mul(S(-h),mul(u,sd)),pos)); } } }
// Voigt: k and y are the scaled inverse Gaussian width and Lorentzian half width, V0 and dV0 the value and slope at the centre, a[] Weideman's coefficients
EXPORT(voigt) void voigt(int n,const double*E,const double*p,double*M,double**J,const double*a,int N,double WL,double k,double y,double V0,double dV0){
  const double h=p[0],sp=1.1283791670955126; const V iV=S(1/V0),A=S(WL+y),A2=S((WL+y)*(WL+y)),nr=S(WL-y),Y=S(y); for(int i=0;i<n;i+=2){ V x=mul(sub(L(E+i),S(p[1])),S(k)),q=dvd(S(1),add(A2,mul(x,x))),zr=mul(sub(mul(nr,A),mul(x,x)),q),zi=mul(mul(x,add(A,nr)),q),pr=S(0),pi=S(0); for(int j=N-1;j>=0;j--){ V t=add(sub(mul(pr,zr),mul(pi,zi)),S(a[j])); pi=add(mul(pr,zi),mul(pi,zr)); pr=t; }
    V ir=mul(A,q),ii=mul(x,q),sr=sub(mul(ir,ir),mul(ii,ii)),si=mul(S(2),mul(ir,ii)),K=add(mul(S(2),sub(mul(pr,sr),mul(pi,si))),mul(S(sp/2),ir)),I=add(mul(S(2),add(mul(pr,si),mul(pi,sr))),mul(S(sp/2),ii)),g=mul(K,iV),Kx=mul(mul(S(-2),sub(mul(x,K),mul(Y,I))),iV),Ky=sub(mul(S(2),add(mul(x,I),mul(Y,K))),S(sp)),gy=mul(sub(Ky,mul(g,S(dV0))),iV);
    W(M+i,add(L(M+i),mul(S(h),g))); W(J[0]+i,g); W(J[1]+i,mul(S(-h*k),Kx)); W(J[2]+i,mul(S(-h/p[2]),add(mul(x,Kx),mul(Y,gy)))); W(J[3]+i,mul(S(h*k/2),gy)); } }
EXPORT(axpy) void axpy(int n,double*y,double k,const double*x){ for(int i=0;i<n;i+=2) W(y+i,add(L(y+i),mul(S(k),L(x+i)))); }
EXPORT(cost) double cost(int n,const double*y,const double*M,const double*w){ V s=S(0); for(int i=0;i<n;i+=2){ V r=sub(L(y+i),L(M+i)); s=add(s,mul(L(w+i),mul(r,r))); } return SUM(s); }
// g = X' W (y-M), H = X' W X
EXPORT(normal) void normal(int n,int m,double**X,const double*w,const double*y,const double*M,double*H,double*g,double*t){
  for(int a=0;a<m;a++){ const double*x=X[a]; V s=S(0); for(int i=0;i<n;i+=2){ V v=mul(L(w+i),L(x+i)); W(t+i,v); s=add(s,mul(v,sub(L(y+i),L(M+i)))); } g[a]=SUM(s);
    int b=a; for(;b+1<m;b+=2){ const double*p=X[b],*q=X[b+1]; V u=S(0),v=S(0); for(int i=0;i<n;i+=2){ V z=L(t+i); u=add(u,mul(z,L(p+i))); v=add(v,mul(z,L(q+i))); } H[a*m+b]=H[b*m+a]=SUM(u); H[a*m+b+1]=H[(b+1)*m+a]=SUM(v); } if(b<m){ const double*p=X[b]; V u=S(0); for(int i=0;i<n;i+=2) u=add(u,mul(L(t+i),L(p+i))); H[a*m+b]=H[b*m+a]=SUM(u); } } }
