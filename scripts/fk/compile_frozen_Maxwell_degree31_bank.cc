#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

template <class T>
std::vector<T> read(const std::string& p, size_t n) {
    std::vector<T> x(n);
    std::ifstream f(p, std::ios::binary);
    if (!f.read(reinterpret_cast<char*>(x.data()), x.size()*sizeof(T)) || f.peek()!=EOF)
        throw std::runtime_error("incorrect input length: "+p);
    return x;
}
template <class T>
void dump(const std::string& p, const std::vector<T>& x) {
    std::ofstream f(p, std::ios::binary);
    if (!f.write(reinterpret_cast<const char*>(x.data()), x.size()*sizeof(T)))
        throw std::runtime_error("cannot write: "+p);
}
using Z=std::array<int32_t,2>;
constexpr int TRI=4960, PAIR=496, A=165, N=320, D=32, TPL=45705;
struct Packet { int form,kind,k,l,v,axis,c; };

int main(int argc,char**argv) {
    if(argc!=3) return 2;
    std::string d=argv[1];
    auto file=read<char>(argv[2],12+28*TPL);
    if(std::memcmp(file.data(),"FKSTRA31",8)!=0) return 3;
    int ct=0; std::memcpy(&ct,file.data()+8,4);
    if(ct!=TPL) return 4;
    auto gamma=read<int16_t>(d+"/gamma.i16",2048*D);
    auto dual=read<int16_t>(d+"/h-dual.i16",320*4);
    auto b=read<int16_t>(d+"/raw-twoB.i16",32*32*2);
    std::array<int,2048> geom{};
    std::array<int,32768> tr{},pa{};
    auto idx=[](int a,int b,int c){return a+32*b+1024*c;};
    auto pair=[](int a,int b){return a+32*b;};
    int i=0,k=0;
    for(int a=0;a<32;a++) for(int c=a+1;c<32;c++){
        pa[pair(a,c)]=++k;pa[pair(c,a)]=-k;
        for(int e=c+1;e<32;e++){
            ++i;
            tr[idx(a,c,e)]=tr[idx(c,e,a)]=tr[idx(e,a,c)]=i;
            tr[idx(a,e,c)]=tr[idx(c,a,e)]=tr[idx(e,c,a)]=-i;
        }
    }
    if(k!=PAIR || i!=TRI) return 5;
    i=0;
    for(int a=0;a<11;a++)for(int c=a+1;c<11;c++)for(int e=c+1;e<11;e++)
        geom[(1<<a)|(1<<c)|(1<<e)]=i++;
    std::array<std::vector<Packet>,A> records;
    for(int j=0;j<TPL;j++) {
        Packet p;
        std::memcpy(&p,file.data()+12+28*j,28);
        records.at(geom.at(p.form)).push_back(p);
    }
    int max3=0,max1=0,max2=0;
    std::ofstream co(d+"/cube-raw.i16",std::ios::binary),lo(d+"/linear-raw.i32",std::ios::binary),
                  zo(d+"/scale-raw.i32",std::ios::binary);
    for(auto& entries:records) {
        std::vector<int32_t> cube(11*D*TRI);
        std::vector<Z> line(11*D*D), scale(PAIR+1);
        for(auto [form,kind,K,L,v,axis,mul]:entries) {
            if(kind==2) {
                for(int s=0;s<D;s++) {
                    int t=gamma[K*D+s],u=std::abs(t)-1,c=11*mul*(t<0?-1:1);
                    int a=pa[pair(u,s)];
                    if(a) scale[std::abs(a)-1][1]+=a<0?-c:c;
                    // For the constant slot the raw bank holds FOUR times the coefficient.
                    scale[PAIR][0]-=c*b[2*(u*D+s)+1];
                    scale[PAIR][1]+=c*b[2*(u*D+s)];
                }
                continue;
            }
            if(kind==1 && axis!=7 && axis!=8) continue;
            for(int s=0;s<D;s++) {
                int t=gamma[L*D+s],w=std::abs(t)-1,cf=mul*(t<0?-1:1);
                int j=v*D+s;
                if(kind==1) {
                    if(axis==7) line[j*D+w][1]+=cf;
                    else line[j*D+w][0]-=cf;
                    continue;
                }
                for(int e=0;e<D;e++){
                    int a=gamma[K*D+e],u=std::abs(a)-1,z=cf*(a<0?-1:1);
                    int id=tr[idx(u,e,w)];
                    if(id) cube[j*TRI+std::abs(id)-1]+=id<0?-z:z;
                    for(int r=0;r<2;r++){
                        line[j*D+w][r]+=z*b[2*(u*D+e)+r];
                        line[j*D+e][r]-=z*b[2*(u*D+w)+r];
                        line[j*D+u][r]+=z*b[2*(e*D+w)+r];
                    }
                }
            }
        }
        std::vector<int16_t> cr(N*TRI);
        std::vector<Z> lr(N*D);
        for(int h=0;h<N;h++){
            const auto* t=dual.data()+4*h;
            int va=t[0]*D+t[1], sa=t[2], vb=t[3]%D, sb=t[3]>=D?-1:1;
            for(int z=0;z<TRI;z++){
                int q=sa*cube[va*TRI+z]+sb*cube[vb*TRI+z];
                if(std::abs(q)>=32768) return 6;
                cr[h*TRI+z]=q;
                max3=std::max(max3,std::abs(q));
            }
            for(int z=0;z<D;z++)for(int r=0;r<2;r++){
                int q=sa*line[va*D+z][r]+sb*line[vb*D+z][r];
                lr[h*D+z][r]=q;
                max1=std::max(max1,std::abs(q));
            }
        }
        for(auto a:scale) for(auto b:a) max2=std::max(max2,std::abs(b));
        co.write(reinterpret_cast<const char*>(cr.data()),cr.size()*sizeof(int16_t));
        lo.write(reinterpret_cast<const char*>(lr.data()),lr.size()*sizeof(Z));
        zo.write(reinterpret_cast<const char*>(scale.data()),scale.size()*sizeof(Z));
    }
    if(!co||!lo||!zo) return 7;
    std::printf("{\"compiled_plan_records\":%d,\"cubic_max\":%d,\"twice_linear_max\":%d,\"scaled_scalar_max\":%d}\n",
                TPL,max3,max1,max2);
}
