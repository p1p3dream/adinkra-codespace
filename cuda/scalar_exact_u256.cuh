#pragma once
// Bounded unsigned arithmetic for eight-prime device reconstruction.
namespace exact256 {
struct U {uint64_t w[4];};
__device__ U from128(unsigned __int128 x){return U{{uint64_t(x),uint64_t(x>>64),0,0}};}
__device__ int cmp(const U& a,const U& b){for(int i=3;i>=0;--i)if(a.w[i]!=b.w[i])return a.w[i]>b.w[i]?1:-1;return 0;}
__device__ bool zero(const U& a){return !(a.w[0]|a.w[1]|a.w[2]|a.w[3]);}
__device__ U add(U a,const U& b,unsigned* bad){uint64_t carry=0;for(int i=0;i<4;++i){unsigned __int128 t=(unsigned __int128)a.w[i]+b.w[i]+carry;a.w[i]=t;carry=t>>64;}if(carry)atomicAdd(bad,1u);return a;}
__device__ U sub(U a,const U& b){uint64_t borrow=0;for(int i=0;i<4;++i){unsigned __int128 t=(unsigned __int128)b.w[i]+borrow;borrow=(unsigned __int128)a.w[i]<t;a.w[i]-=uint64_t(t);}return a;}
__device__ U small(U a,uint64_t m,unsigned* bad){uint64_t carry=0;for(int i=0;i<4;++i){unsigned __int128 t=(unsigned __int128)a.w[i]*m+carry;a.w[i]=t;carry=t>>64;}if(carry)atomicAdd(bad,1u);return a;}
__device__ uint64_t mod(const U& a,uint64_t p){uint64_t r=0;for(int i=3;i>=0;--i)r=(((unsigned __int128)r<<64)|a.w[i])%p;return r;}
__device__ U shift(U a,unsigned* bad){uint64_t carry=0;for(int i=0;i<4;++i){uint64_t next=a.w[i]>>63;a.w[i]=(a.w[i]<<1)|carry;carry=next;}if(carry)atomicAdd(bad,1u);return a;}
__device__ U divide(const U& a,const U& b,U& remainder,unsigned* bad){U q{},r{};if(zero(b)){atomicAdd(bad,1u);return q;}for(int i=255;i>=0;--i){r=shift(r,bad);r.w[0]|=(a.w[i/64]>>(i%64))&1;if(cmp(r,b)>=0){r=sub(r,b);q.w[i/64]|=uint64_t(1)<<(i%64);}}remainder=r;return q;}
__device__ unsigned __int128 narrow(const U& a,unsigned* bad){if(a.w[2]||a.w[3])atomicAdd(bad,1u);return ((unsigned __int128)a.w[1]<<64)|a.w[0];}
__global__ void controls(unsigned* bad){int i=threadIdx.x;if(i>=256)return;unsigned __int128 divisor=((unsigned __int128)1<<(i%119))+31337+i,rest=(i*7919ULL+17)%31337;uint64_t factor=1000003+104729ULL*i;U b=from128(divisor),a=add(small(b,factor,bad),from128(rest),bad),r{};auto q=divide(a,b,r,bad);if(cmp(q,from128(factor))||cmp(r,from128(rest)))atomicAdd(bad,1u);for(int j=0;j<3;++j){uint64_t p=j==0?1000000007:j==1?1000000009:998244353,expected=((divisor%p)*factor+rest)%p;if(mod(a,p)!=expected)atomicAdd(bad,1u);}}
}
