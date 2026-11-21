// Necessary image test for zero-derivative 429+4290 auxiliary injections.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
namespace auxiliary {
constexpr int COLS=605+5082;
struct Report {unsigned gamma_bad[2],image_rank[2][3],augmented_rank[2][3],annihilator_bad[2],
    defect_image_nonzeros[2],defect_image_rank[2][3],form_ranks[2][6][3];};
__device__ int choose(int n,int k){int v=1;for(int j=1;j<=k;++j)v=v*(n-j+1)/j;return v;}
__device__ void combination(int x,int n,int*b){int next=0;for(int j=0;j<n;++j){while(x>=choose(10-next,n-j-1)){x-=choose(10-next,n-j-1);++next;}b[j]=next++;}}
__device__ void emit(int*column,const full_susy::Step*g,int a,const int*b,int p,int alpha,int coefficient){auto v=full_susy::word(g,b,p,alpha);column[a*32+v.to]+=coefficient*v.sign;}
__global__ void injections(const full_susy::Step*g,int*ambient){int col=blockIdx.x*blockDim.x+threadIdx.x;if(col>=COLS)return;
    int p=col<605?2:5,n=choose(11,p),local=col<605?col:col-605,u=local/n,b[5],position=-1;combination(local%n,p,b);
    for(int j=0;j<p;++j)if(b[j]==u)position=j;
    for(int case_id=0;case_id<2;++case_id){int alpha=case_id?16:0;auto*out=ambient+(case_id*COLS+col)*352;emit(out,g,u,b,p,alpha,210);
        if(position<0){int all[6],count=0,upos=0;for(int a=0;a<11;++a){bool selected=a==u;for(int j=0;j<p;++j)selected|=b[j]==a;
            if(selected){if(a==u)upos=count;all[count++]=a;}}
            for(int j=0;j<=p;++j){int rest[5],k=0;for(int t=0;t<=p;++t)if(t!=j)rest[k++]=all[t];
                emit(out,g,all[j],rest,p,alpha,-210/(p+1)*((upos+j)&1?-1:1));}}
        else{int tail[4],k=0;for(int j=0;j<p;++j)if(j!=position)tail[k++]=b[j];
            for(int a=0;a<11;++a){bool selected=false;for(int j=0;j<p-1;++j)selected|=tail[j]==a;if(selected)continue;
                int form[5],j=0,apos=0;for(int v=0;v<11;++v){bool use=v==a;for(int t=0;t<p-1;++t)use|=tail[t]==v;
                    if(use){if(v==a)apos=j;form[j++]=v;}}
                emit(out,g,a,form,p,alpha,-210/(12-p)*(a?1:-1)*(u?1:-1)*((apos+position)&1?-1:1));}}
    }
}
__global__ void reduce(const int*ambient,int*l,const full_susy::Step*g,Report*r){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<2*COLS*320){int which=x/(COLS*320),col=(x/320)%COLS,row=x%320;auto*a=ambient+(which*COLS+col)*352;
        l[x]=a[32+row]-(row<32?a[row]:0);}
    if(x<2*COLS*32){int which=x/(COLS*32),col=(x/32)%COLS,t=x%32,z=0;auto*a=ambient+(which*COLS+col)*352;
        for(int v=0;v<11;++v)for(int f=0;f<32;++f){auto gamma=g[v*32+f];if(gamma.to==t)z+=gamma.sign*a[v*32+f];}
        if(z)atomicAdd(r->gamma_bad+which,1u);}
}
__global__ void augment(const int64_t*g,const int*d,int64_t*out,int alpha){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=320*320)return;
    int row=x/320,col=x%320;int64_t v=g[x];for(int j=0;j<320;++j)v+=int64_t(d[(alpha*320+row)*320+j])*d[(alpha*320+col)*320+j];out[x]=v;
}
__global__ void annihilator(const full_susy::Step*g,int*w){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=32*320)return;
    int row=x/320,col=x%320,v=col/32+1,f=col%32,z=0;for(int t=0;t<2;++t){int axes[2]={t,v};auto a=full_susy::word(g,axes,2,f);if(a.to==row)z+=a.sign;}w[x]=z;
}
__global__ void annihilator_checks(const int*w,const int*l,const int*d,int*wd,Report*r){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<2*COLS*32){int which=x/(COLS*32),col=(x/32)%COLS,row=x%32,z=0;
        for(int k=0;k<320;++k)if(w[row*320+k])z+=w[row*320+k]*l[(which*COLS+col)*320+k];if(z)atomicAdd(r->annihilator_bad+which,1u);}
    if(x<2*320*32){int which=x/(320*32),col=(x/32)%320,row=x%32,alpha=which?16:0,z=0;
        for(int k=0;k<320;++k)if(w[row*320+k])z+=w[row*320+k]*d[(alpha*320+k)*320+col];wd[x]=z;if(z)atomicAdd(r->defect_image_nonzeros+which,1u);}
}
__global__ void form_images(const full_susy::Step*g,int*out){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=2*1024*32)return;
    int which=x/(1024*32),col=(x/32)%1024,row=x%32,p=0,offsets[7]={0,1,12,67,232,562,1024},axes[7];
    while(col>=offsets[p+1])++p;combination(col-offsets[p],p,axes+1);int z=0;
    for(int t=0;t<2;++t){axes[0]=t;auto v=full_susy::word(g,axes,p+1,which?16:0);if(v.to==row)z+=11*v.sign;}out[x]=z;
}
}
int main(int argc,char**argv){using namespace auxiliary;try{if(argc!=3)throw std::runtime_error("usage: auxiliary_hook_probe BASIS.bin OUTPUT.json");
    std::ifstream in(argv[1],std::ios::binary);in.seekg(16392);std::vector<int8_t>hg(12288);in.read((char*)hg.data(),hg.size());if(!in)throw std::runtime_error("basis read");
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*st=alloc<full_susy::Step>(352);auto*s=alloc<full_susy::Stats>(1);
    auto*bf=alloc<int>(32*175*320),*fb=alloc<int>(32*320*175),*d=alloc<int>(32*320*320);auto*old=alloc<defect::Result>(1);auto*r=alloc<Report>(1);
    auto*ambient=alloc<int>(2*COLS*352),*l=alloc<int>(2*COLS*320);auto*gram=alloc<int64_t>(2*320*320),*aug=alloc<int64_t>(2*320*320);auto*w=alloc<unsigned>(3*320*320);
    auto*wa=alloc<int>(32*320),*wd=alloc<int>(2*320*32),*forms=alloc<int>(2*1024*32);auto*small=alloc<int64_t>(32*32);
    full_susy::steps<<<4,256>>>(g,g+11264,st,s);defect::maps_bf<<<(32*175*320+255)/256,256>>>(st,g+11264,bf);defect::maps_fb<<<(32*175*320+255)/256,256>>>(st,fb);
    defect::diagonal_closure<<<dim3(400,32),dim3(16,16)>>>(bf,fb,s,d,old);injections<<<(COLS+255)/256,256>>>(st,ambient);
    reduce<<<(2*COLS*320+255)/256,256>>>(ambient,l,st,r);
    annihilator<<<40,256>>>(st,wa);annihilator_checks<<<(2*COLS*32+255)/256,256>>>(wa,l,d,wd,r);form_images<<<256,256>>>(st,forms);
    for(int c=0;c<2;++c){defect::gram<<<dim3(20,20),dim3(16,16)>>>(l+c*COLS*320,gram+c*320*320,COLS,320);
        augment<<<400,256>>>(gram+c*320*320,d,aug+c*320*320,c?16:0);defect::rank<<<3,256>>>(gram+c*320*320,w,r->image_rank[c],320);
        defect::rank<<<3,256>>>(aug+c*320*320,w,r->augmented_rank[c],320);}
    const int offsets[7]={0,1,12,67,232,562,1024};
    for(int c=0;c<2;++c){defect::gram<<<dim3(2,2),dim3(16,16)>>>(wd+c*320*32,small,320,32);defect::rank<<<3,256>>>(small,w,r->defect_image_rank[c],32);
        for(int p=0;p<6;++p){defect::gram<<<dim3(2,2),dim3(16,16)>>>(forms+(c*1024+offsets[p])*32,small,offsets[p+1]-offsets[p],32);
            defect::rank<<<3,256>>>(small,w,r->form_ranks[c][p],32);}}
    ck(cudaGetLastError());ck(cudaDeviceSynchronize());Report h{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));
    printf("gamma=%u,%u image=%u,%u augmented=%u,%u\n",h.gamma_bad[0],h.gamma_bad[1],h.image_rank[0][0],h.image_rank[1][0],h.augmented_rank[0][0],h.augmented_rank[1][0]);
    if(h.gamma_bad[0]||h.gamma_bad[1])throw std::runtime_error("gamma trace gate");
    if(h.annihilator_bad[0]||h.annihilator_bad[1]||!h.defect_image_nonzeros[0])throw std::runtime_error("exact annihilator gate");
    std::vector<int64_t>host(4*320*320);ck(cudaMemcpy(host.data(),gram,2*320*320*8,cudaMemcpyDeviceToHost));ck(cudaMemcpy(host.data()+2*320*320,aug,2*320*320*8,cudaMemcpyDeviceToHost));
    std::vector<int>hw(32*320),hwd(2*320*32),hforms(2*1024*32);ck(cudaMemcpy(hw.data(),wa,hw.size()*4,cudaMemcpyDeviceToHost));
    ck(cudaMemcpy(hwd.data(),wd,hwd.size()*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hforms.data(),forms,hforms.size()*4,cudaMemcpyDeviceToHost));
    std::ofstream data(std::string(argv[2])+".bin",std::ios::binary);data.write("AUXHOOK2",8);data.write((char*)host.data(),host.size()*8);
    data.write((char*)hw.data(),hw.size()*4);data.write((char*)hwd.data(),hwd.size()*4);data.write((char*)hforms.data(),hforms.size()*4);data.close();
    std::ofstream out(std::string(argv[2])+".tmp");out<<"{\"schema\":\"auxiliary-hook-image-probe-v1\",\"passed\":true,\"gamma_trace_residuals\":[0,0],\"cases\":[";
    for(int c=0;c<2;++c){out<<(c?",":"")<<"{\"charge\":"<<(c?16:0)<<",\"image_rank_lower_bounds\":[";for(int p=0;p<3;++p)out<<(p?",":"")<<h.image_rank[c][p];
        out<<"],\"augmented_rank_lower_bounds\":[";for(int p=0;p<3;++p)out<<(p?",":"")<<h.augmented_rank[c][p];
        out<<"],\"annihilator_times_injection_residuals\":"<<h.annihilator_bad[c]<<",\"annihilator_times_defect_nonzeros\":"<<h.defect_image_nonzeros[c]<<",\"annihilator_defect_rank\":[";
        for(int p=0;p<3;++p)out<<(p?",":"")<<h.defect_image_rank[c][p];out<<"],\"pure_gamma_trace_form_image_rank_lower_bounds\":[";
        for(int p=0;p<6;++p){out<<(p?",":"")<<"[";for(int j=0;j<3;++j)out<<(j?",":"")<<h.form_ranks[c][p][j];out<<"]";}out<<"]}";}
    out<<"],\"exact_annihilator\":\"W=slash(p) Gamma dot psi on the canonical gauge quotient\",\"boundary\":\"Exact W L=0 and W D_0 nonzero exclude the stated zero-derivative gamma-traceless auxiliary injections with unchanged old laws. Form images test only the missing projected directions, not a full completion.\"}\n";
    out.close();if(!data||!out||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("output write");
    ck(cudaFree(g));ck(cudaFree(st));ck(cudaFree(s));ck(cudaFree(bf));ck(cudaFree(fb));ck(cudaFree(d));ck(cudaFree(old));ck(cudaFree(r));
    ck(cudaFree(ambient));ck(cudaFree(l));ck(cudaFree(gram));ck(cudaFree(aug));ck(cudaFree(w));ck(cudaFree(wa));ck(cudaFree(wd));ck(cudaFree(forms));ck(cudaFree(small));return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
