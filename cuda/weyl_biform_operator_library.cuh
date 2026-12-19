#pragma once
// Sparse exact double-form operations. The two exterior factors commute.
#include "physical_section_generator_types.cuh"
namespace biform {
struct Entry {int key,reserved;int64_t re,im;};
template<int CAP> struct Tensor {int count;Entry entry[CAP];};
struct Stats {unsigned bad,max_sparse,projector_columns,projector_entries,witnesses,kernel_columns,dimension_rows,tail_witnesses,trace_controls;unsigned long long max_coefficient;};
struct WorkStats {unsigned bad,max_sparse;unsigned long long max_coefficient;};
__device__ void merge_work(const WorkStats& work,Stats* stats) {
    if(work.bad)atomicAdd(&stats->bad,work.bad);
    atomicMax(&stats->max_sparse,work.max_sparse);
    atomicMax(&stats->max_coefficient,work.max_coefficient);
}
enum Op {E,F,G,L,DX,WEDGE_X,WEDGE_Y};
__device__ int eta(int a){return a?1:-1;}
__device__ int sign(int mask,int a){return __popc(unsigned(mask&((1<<a)-1)))%2?-1:1;}
template<int CAP> __device__ void add(Tensor<CAP>& out,int key,int64_t re,int64_t im,WorkStats* stats) {
    if(!re&&!im)return;
    for(int j=0;j<out.count;++j)if(out.entry[j].key==key) {
        re+=out.entry[j].re;im+=out.entry[j].im;
        if(llabs(re)>1000000000000LL||llabs(im)>1000000000000LL){++stats->bad;return;}
        out.entry[j].re=re;out.entry[j].im=im;
        stats->max_coefficient=max(stats->max_coefficient,(unsigned long long)max(llabs(re),llabs(im)));return;
    }
    if(out.count>=CAP||llabs(re)>1000000000000LL||llabs(im)>1000000000000LL){++stats->bad;return;}
    out.entry[out.count++]={key,0,re,im};stats->max_sparse=max(stats->max_sparse,unsigned(out.count));
    stats->max_coefficient=max(stats->max_coefficient,(unsigned long long)max(llabs(re),llabs(im)));
}
template<int CAP> __device__ void compact(Tensor<CAP>& t){int count=0;for(int i=0;i<t.count;++i)if(t.entry[i].re||t.entry[i].im)t.entry[count++]=t.entry[i];t.count=count;}
template<int CAP> __device__ void axpy(Tensor<CAP>& out,const Tensor<CAP>& in,int re,int im,WorkStats* stats) {
    for(int j=0;j<in.count;++j){auto v=in.entry[j];add(out,v.key,re*v.re-im*v.im,re*v.im+im*v.re,stats);}compact(out);
}
template<int CAP> __device__ void assign(Tensor<CAP>& out,const Tensor<CAP>& in,int scale,WorkStats* stats){out.count=0;axpy(out,in,scale,0,stats);}
template<int CAP> __device__ void act(const Tensor<CAP>& in,Tensor<CAP>& out,Op op,WorkStats* stats,int fixed=-1) {
    out.count=0;
    for(int j=0;j<in.count;++j) {
        auto v=in.entry[j];int x=v.key>>11,y=v.key&2047;
        for(int a=0;a<11;++a) {
            if(fixed>=0&&a!=fixed)continue;
            int bit=1<<a,u=x,w=y,c=0;
            if(op==E && (y&bit)&&!(x&bit)){u^=bit;w^=bit;c=sign(x,a)*sign(y,a);}
            if(op==F && (x&bit)&&!(y&bit)){u^=bit;w^=bit;c=sign(x,a)*sign(y,a);}
            if(op==G && !(x&bit)&&!(y&bit)){u^=bit;w^=bit;c=eta(a)*sign(x,a)*sign(y,a);}
            if(op==L && (x&bit)&&(y&bit)){u^=bit;w^=bit;c=eta(a)*sign(x,a)*sign(y,a);}
            if(op==DX&&(x&bit)){u^=bit;c=eta(a)*sign(x,a);}
            if(op==WEDGE_X&&!(x&bit)){u^=bit;c=sign(x,a);}
            if(op==WEDGE_Y&&!(y&bit)){w^=bit;c=sign(y,a);}
            if(c)add(out,(u<<11)|w,c*v.re,c*v.im,stats);
        }
    }
    compact(out);
}
// Output is 2*r*(r+1) times the Young projection on bidegree (r,2).
template<int CAP> __device__ void young(const Tensor<CAP>& in,Tensor<CAP>& out,Tensor<CAP>& a,Tensor<CAP>& b,int r,WorkStats* stats) {
    act(in,a,E,stats);act(a,b,F,stats);assign(out,in,2*r*(r+1),stats);axpy(out,b,-2*(r+1),0,stats);
    act(a,b,E,stats);act(b,a,F,stats);act(a,b,F,stats);axpy(out,b,1,0,stats);
}
// Input already has Young symmetry. Output is 180 times its Weyl projection.
template<int CAP> __device__ void weyl(const Tensor<CAP>& in,Tensor<CAP>& out,Tensor<CAP>& a,Tensor<CAP>& b,WorkStats* stats) {
    act(in,a,L,stats);act(a,b,G,stats);assign(out,in,180,stats);axpy(out,b,-20,0,stats);
    act(a,b,L,stats);act(b,a,G,stats);act(a,b,G,stats);axpy(out,b,1,0,stats);
}
// Input has Young symmetry in bidegree (3,2). Remove g^2 V.
template<int CAP> __device__ void remove_vector(const Tensor<CAP>& in,Tensor<CAP>& out,Tensor<CAP>& a,Tensor<CAP>& b,WorkStats* stats) {
    act(in,a,L,stats);act(a,b,L,stats);act(b,a,G,stats);act(a,b,G,stats);
    assign(out,in,180,stats);axpy(out,b,-1,0,stats);
}
template<int CAP> __device__ void null_wedge(const Tensor<CAP>& in,Tensor<CAP>& out,Tensor<CAP>& a,Tensor<CAP>& b,int which,int number,WorkStats* stats) {
    act(in,a,which?WEDGE_Y:WEDGE_X,stats,2*number-1);assign(out,a,1,stats);
    act(in,b,which?WEDGE_Y:WEDGE_X,stats,2*number);axpy(out,b,0,1,stats);
}
}
