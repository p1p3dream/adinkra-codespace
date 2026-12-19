// Polynomial radical generators and the four-form seed away from one null chart.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"

namespace covariant_seed {
constexpr int PAIRS = 496, FORMS = 330;
struct Result {
    unsigned slash_bad, left_radical_bad, antisymmetry_bad, closed_bad,
        coclosed_bad, chart_bad, overlap_bad, max_seed, mutation_bad;
    unsigned radical_rank[3], image_rank[3];
    unsigned quadratic_identity_bad, quadratic_mutation_bad;
};

__device__ int choose(int n, int k) {
    if (n < k || k < 0) return 0;
    int v = 1;
    for (int j = 1; j <= k; ++j) v = v * (n - j + 1) / j;
    return v;
}

__device__ void tuple(int index, int degree, int* axes) {
    int start = 0;
    for (int pos = 0; pos < degree; ++pos) {
        for (int a = start; a < 11; ++a) {
            int count = choose(10 - a, degree - pos - 1);
            if (index < count) { axes[pos] = a; start = a + 1; break; }
            index -= count;
        }
    }
}

__device__ int index4(int* a, int& sign) {
    sign = 1;
    for (int i = 0; i < 4; ++i) for (int j = i + 1; j < 4; ++j) {
        if (a[i] == a[j]) { sign = 0; return 0; }
        if (a[i] > a[j]) { int t = a[i]; a[i] = a[j]; a[j] = t; sign = -sign; }
    }
    int index = 0, start = 0;
    for (int pos = 0; pos < 4; ++pos) {
        for (int v = start; v < a[pos]; ++v) index += choose(10 - v, 3 - pos);
        start = a[pos] + 1;
    }
    return index;
}

__device__ int entry(const int* seed, int col, int a, int b, int c, int d) {
    int axes[4] = {a,b,c,d}, sign;
    int row = index4(axes, sign);
    return sign * seed[row * PAIRS + col];
}

__device__ void spinor_pair(int index, int& a, int& b) {
    a = 0;
    while (index >= 31 - a) { index -= 31 - a; ++a; }
    b = a + 1 + index;
}

__global__ void slash_matrix(const full_susy::Step* g, const int* p, int* n) {
    int x = blockIdx.x * blockDim.x + threadIdx.x;
    if (x >= 1024) return;
    int row = x / 32, col = x % 32, z = 0;
    for (int a = 0; a < 11; ++a) {
        auto v = g[a * 32 + col];
        if (v.to == row) z += p[a] * v.sign;
    }
    n[x] = z;
}

__global__ void slash_checks(const int* n, const int8_t* c, Result* r) {
    int x = blockIdx.x * blockDim.x + threadIdx.x;
    if (x >= 1024) return;
    int row = x / 32, col = x % 32, square = 0, left = 0;
    for (int k = 0; k < 32; ++k) {
        square += n[row * 32 + k] * n[k * 32 + col];
        // N^T C N must vanish, so every radical column is also left-null.
        for (int j = 0; j < 32; ++j)
            left += n[j * 32 + row] * c[j * 32 + k] * n[k * 32 + col];
    }
    if (square) atomicAdd(&r->slash_bad, 1u);
    if (left) atomicAdd(&r->left_radical_bad, 1u);
}

// C and each gamma word are signed permutations. Store the one output row
// and sign per input column, rather than multiplying dense 32-square matrices.
__global__ void bilinear_steps(const full_susy::Step* g, const int8_t* c,
                              full_susy::Step* bilinear, Result* r) {
    int x = blockIdx.x * blockDim.x + threadIdx.x;
    if (x >= FORMS * 32) return;
    int axes[4]; tuple(x / 32, 4, axes);
    auto v = full_susy::word(g, axes, 4, x % 32);
    if (axes[0] == 0) v.sign = -v.sign;
    int count = 0;
    full_susy::Step out{};
    for (int a = 0; a < 32; ++a) if (c[a * 32 + v.to]) {
        out = {a, v.sign * c[a * 32 + v.to]}; ++count;
    }
    if (count != 1) atomicAdd(&r->antisymmetry_bad, 1u);
    bilinear[x] = out;
}

__global__ void bilinear_antisymmetry(const full_susy::Step* bilinear, Result* r) {
    int x = blockIdx.x * blockDim.x + threadIdx.x;
    if (x >= FORMS * 32) return;
    int form = x / 32, col = x % 32;
    auto v = bilinear[x];
    auto reverse = bilinear[form * 32 + v.to];
    if (v.to == col || reverse.to != col || reverse.sign != -v.sign)
        atomicAdd(&r->antisymmetry_bad, 1u);
}

__device__ int constant_form(const full_susy::Step* bilinear, int alpha, int beta,
                            int a, int b, int c, int d) {
    int axes[4]={a,b,c,d}, sign;
    int form=index4(axes,sign);
    auto v=bilinear[form*32+beta];
    return v.to==alpha ? sign*v.sign : 0;
}

// Check every homogeneous quadratic momentum coefficient, not momentum samples:
// N^T H N = -s H + 2 p wedge i_(p sharp) H, H=C Gamma_(4).
__global__ void quadratic_identity(const full_susy::Step* gamma,
                                   const full_susy::Step* bilinear, Result* r,
                                   bool mutation=false) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=66*FORMS*PAIRS) return;
    int pair=x/(FORMS*PAIRS), form=(x/PAIRS)%FORMS, alpha,beta;
    spinor_pair(x%PAIRS,alpha,beta);
    int a=0;
    while(pair>=11-a) { pair-=11-a; ++a; }
    int b=a+pair;
    auto ra=gamma[a*32+alpha], sb=gamma[b*32+beta];
    auto h=bilinear[form*32+sb.to];
    int lhs=(h.to==ra.to ? ra.sign*sb.sign*h.sign : 0);
    if(a!=b) {
        auto rb=gamma[b*32+alpha], sa=gamma[a*32+beta];
        auto reverse=bilinear[form*32+sa.to];
        if(reverse.to==rb.to) lhs+=rb.sign*sa.sign*reverse.sign;
    }
    auto base=bilinear[form*32+beta];
    int rhs=a==b && base.to==alpha ? -(a==0?-1:1)*base.sign : 0;
    int axes[4]; tuple(form,4,axes);
    int wedge=0;
    for(int omit=0;omit<4;++omit) {
        int rest[3],j=0;
        for(int i=0;i<4;++i) if(i!=omit) rest[j++]=axes[i];
        int sign=omit%2?-1:1;
        if(axes[omit]==a)
            wedge+=2*sign*(b==0?-1:1)*constant_form(bilinear,alpha,beta,b,rest[0],rest[1],rest[2]);
        if(a!=b && axes[omit]==b)
            wedge+=2*sign*(a==0?-1:1)*constant_form(bilinear,alpha,beta,a,rest[0],rest[1],rest[2]);
    }
    rhs+=mutation ? -wedge : wedge;
    if(lhs!=rhs) atomicAdd(mutation?&r->quadratic_mutation_bad:&r->quadratic_identity_bad,1u);
}

__global__ void build_seed(const full_susy::Step* bilinear, const int* n,
                          int* seed, Result* r) {
    int x = blockIdx.x * blockDim.x + threadIdx.x;
    if (x >= FORMS * PAIRS) return;
    int form = x / PAIRS, a, b; spinor_pair(x % PAIRS, a, b);
    int z = 0, reverse = 0;
    for (int k = 0; k < 32; ++k) {
        auto v = bilinear[form * 32 + k];
        z += n[v.to * 32 + a] * v.sign * n[k * 32 + b];
        reverse += n[v.to * 32 + b] * v.sign * n[k * 32 + a];
    }
    seed[x] = z;
    if (z != -reverse) atomicAdd(&r->antisymmetry_bad, 1u);
    atomicMax(&r->max_seed, unsigned(abs(z)));
}

__global__ void differential_checks(const int* p, const int* seed, Result* r,
                                   bool mutation = false) {
    int x = blockIdx.x * blockDim.x + threadIdx.x;
    int col = x % PAIRS, form = x / PAIRS;
    if (form < 462) {
        int axes[5]; tuple(form, 5, axes); int z = 0;
        for (int omit = 0; omit < 5; ++omit) {
            int rest[4], j = 0;
            for (int i = 0; i < 5; ++i) if (i != omit) rest[j++] = axes[i];
            z += (omit % 2 ? -1 : 1) * p[axes[omit]] *
                entry(seed, col, rest[0], rest[1], rest[2], rest[3]);
        }
        if (z) atomicAdd(mutation ? &r->mutation_bad : &r->closed_bad, 1u);
    }
    if (form < 165) {
        int a[3]; tuple(form, 3, a); int z = 0;
        for (int i = 0; i < 11; ++i)
            z += (i == 0 ? -p[i] : p[i]) * entry(seed, col, i,a[0],a[1],a[2]);
        if (z) atomicAdd(mutation ? &r->mutation_bad : &r->coclosed_bad, 1u);
    }
}

__global__ void chart_checks(const int* p, const int* seed, Result* r) {
    int x = blockIdx.x * blockDim.x + threadIdx.x;
    int col = x % PAIRS, form = x / PAIRS;
    if (form < FORMS) {
        int a[4]; tuple(form, 4, a);
        for (int chart = 0; chart < 2; ++chart) {
            int z = 0;
            for (int omit = 0; omit < 4; ++omit) {
                int rest[3], j = 0;
                for (int i = 0; i < 4; ++i) if (i != omit) rest[j++] = a[i];
                z += (omit % 2 ? -1 : 1) * p[a[omit]] *
                    entry(seed, col, chart,rest[0],rest[1],rest[2]);
            }
            if (z != p[chart] * seed[form * PAIRS + col]) atomicAdd(&r->chart_bad, 1u);
        }
    }
    if (form < 165) {
        int a[3]; tuple(form, 3, a);
        int difference = p[1] * entry(seed,col,0,a[0],a[1],a[2])
                       - p[0] * entry(seed,col,1,a[0],a[1],a[2]);
        int gauge = p[a[0]] * entry(seed,col,0,1,a[1],a[2])
                  - p[a[1]] * entry(seed,col,0,1,a[0],a[2])
                  + p[a[2]] * entry(seed,col,0,1,a[0],a[1]);
        if (difference != gauge) atomicAdd(&r->overlap_bad, 1u);
    }
}

__global__ void selected_image(const int* seed, int* selected) {
    int x = blockIdx.x * blockDim.x + threadIdx.x;
    if (x >= PAIRS * 84) return;
    int a,b,c; null_arrow::triple(x % 84, a,b,c,2);
    selected[x] = entry(seed, x / 84, 0,a,b,c);
}

__global__ void mutate(int* seed) { if (!threadIdx.x && !blockIdx.x) seed[0] += 1; }
}

int main(int argc, char** argv) {
    using namespace covariant_seed;
    try {
        if (argc != 3) throw std::runtime_error("usage: covariant_seed BASIS.bin OUTPUT.json");
        std::ifstream input(argv[1], std::ios::binary | std::ios::ate);
        if (!input || input.tellg() != 28680) throw std::runtime_error("basis size");
        char magic[8]; input.seekg(0); input.read(magic,8);
        if (std::string(magic,8) != "H1760MJ1") throw std::runtime_error("basis header");
        std::vector<int8_t> host_gamma(12288);
        input.seekg(16392); input.read((char*)host_gamma.data(),host_gamma.size());
        if (!input) throw std::runtime_error("basis read");
        auto* gamma = alloc<int8_t>(12288);
        ck(cudaMemcpy(gamma,host_gamma.data(),12288,cudaMemcpyHostToDevice));
        auto* steps = alloc<full_susy::Step>(352);
        auto* stats = alloc<full_susy::Stats>(1);
        auto* bilinear = alloc<full_susy::Step>(FORMS * 32);
        auto* result = alloc<Result>(1);
        full_susy::steps<<<4,256>>>(gamma,gamma+11264,steps,stats);
        bilinear_steps<<<(FORMS*32+255)/256,256>>>(steps,gamma+11264,bilinear,result);
        full_susy::Stats basis_stats{}; Result preliminary{};
        ck(cudaMemcpy(&basis_stats,stats,sizeof(basis_stats),cudaMemcpyDeviceToHost));
        ck(cudaMemcpy(&preliminary,result,sizeof(preliminary),cudaMemcpyDeviceToHost));
        if (basis_stats.bad || preliminary.antisymmetry_bad) throw std::runtime_error("signed permutation gate");
        bilinear_antisymmetry<<<(FORMS*32+255)/256,256>>>(bilinear,result);
        ck(cudaMemcpy(&preliminary,result,sizeof(preliminary),cudaMemcpyDeviceToHost));
        if (preliminary.antisymmetry_bad) throw std::runtime_error("four-form antisymmetry gate");
        quadratic_identity<<<(66*FORMS*PAIRS+255)/256,256>>>(steps,bilinear,result);
        quadratic_identity<<<(66*FORMS*PAIRS+255)/256,256>>>(steps,bilinear,result,true);
        ck(cudaMemcpy(&preliminary,result,sizeof(preliminary),cudaMemcpyDeviceToHost));
        if(preliminary.quadratic_identity_bad || !preliminary.quadratic_mutation_bad)
            throw std::runtime_error("global quadratic seed identity gate");
        printf("global quadratic coefficients=%d residuals=0 mutation=%u\n",
               66*FORMS*PAIRS,preliminary.quadratic_mutation_bad); fflush(stdout);

        // Covector components, metric (-,+,...,+). Both chosen chart denominators
        // stay nonzero. The second point checks homogeneous scaling separately.
        constexpr int POINTS = 4;
        const int momenta[POINTS][11] = {{1,1},{2,2},{5,3,4},{13,3,4,12}};
        auto* p = alloc<int>(11); auto* n = alloc<int>(1024);
        auto* seed = alloc<int>(FORMS*PAIRS); auto* selected = alloc<int>(PAIRS*84);
        auto* gram = alloc<int64_t>(84*84); auto* workspace = alloc<unsigned>(3*84*84);
        auto* mutated = alloc<int>(FORMS*PAIRS); auto* negative = alloc<Result>(1);
        std::ofstream payload(std::string(argv[2])+".bin",std::ios::binary);
        payload.write("SCOVSE01",8);
        Result summaries[POINTS]{};
        for (int point = 0; point < POINTS; ++point) {
            ck(cudaMemset(result,0,sizeof(Result))); ck(cudaMemset(negative,0,sizeof(Result)));
            ck(cudaMemcpy(p,momenta[point],sizeof(momenta[point]),cudaMemcpyHostToDevice));
            slash_matrix<<<4,256>>>(steps,p,n);
            slash_checks<<<4,256>>>(n,gamma+11264,result);
            build_seed<<<(FORMS*PAIRS+255)/256,256>>>(bilinear,n,seed,result);
            Result bounds{}; ck(cudaMemcpy(&bounds,result,sizeof(bounds),cudaMemcpyDeviceToHost));
            // sum |p_a| <= 32; each slash entry <= 32. The conservative seed
            // bound is 32*32^2=32768, before subsequent integer products.
            if (bounds.slash_bad || bounds.left_radical_bad || bounds.antisymmetry_bad || bounds.max_seed > 32768)
                throw std::runtime_error("coefficient and radical gate");
            differential_checks<<<(462*PAIRS+255)/256,256>>>(p,seed,result);
            chart_checks<<<(FORMS*PAIRS+255)/256,256>>>(p,seed,result);
            selected_image<<<(PAIRS*84+255)/256,256>>>(seed,selected);
            defect::gram<<<dim3(2,2),dim3(16,16)>>>(n,gram,32,32);
            defect::rank<<<3,256>>>(gram,workspace,result->radical_rank,32);
            defect::gram<<<dim3(6,6),dim3(16,16)>>>(selected,gram,PAIRS,84);
            defect::rank<<<3,256>>>(gram,workspace,result->image_rank,84);
            ck(cudaMemcpy(mutated,seed,FORMS*PAIRS*4,cudaMemcpyDeviceToDevice));
            mutate<<<1,1>>>(mutated);
            differential_checks<<<(462*PAIRS+255)/256,256>>>(p,mutated,negative,true);
            ck(cudaGetLastError()); ck(cudaDeviceSynchronize());
            Result h{}, bad{};
            ck(cudaMemcpy(&h,result,sizeof(h),cudaMemcpyDeviceToHost));
            ck(cudaMemcpy(&bad,negative,sizeof(bad),cudaMemcpyDeviceToHost));
            h.mutation_bad=bad.mutation_bad;
            if (h.closed_bad || h.coclosed_bad || h.chart_bad || h.overlap_bad || !h.mutation_bad)
                throw std::runtime_error("differential or chart gate");
            for (int prime=0; prime<3; ++prime)
                if (h.radical_rank[prime]!=16 || h.image_rank[prime]!=84)
                    throw std::runtime_error("radical or image rank gate");
            summaries[point]=h;
            std::vector<int> hn(1024), hs(FORMS*PAIRS);
            ck(cudaMemcpy(hn.data(),n,hn.size()*4,cudaMemcpyDeviceToHost));
            ck(cudaMemcpy(hs.data(),seed,hs.size()*4,cudaMemcpyDeviceToHost));
            payload.write((const char*)momenta[point],sizeof(momenta[point]));
            payload.write((const char*)hn.data(),hn.size()*4);
            payload.write((const char*)hs.data(),hs.size()*4);
            printf("point=%d radical=16,16,16 image=84,84,84 closed=0 coclosed=0 chart=0 overlap=0 mutation=%u max=%u\n",
                   point,h.mutation_bad,h.max_seed); fflush(stdout);
        }
        payload.close();
        std::ofstream report(std::string(argv[2])+".tmp");
        report << "{\"schema\":\"scalar-null-covariant-seed-v1\",\"passed\":true,\"points\":[";
        for (int point=0; point<POINTS; ++point) {
            if (point) report << ',';
            report << "{\"p\":[";
            for(int a=0;a<11;++a) { if(a) report << ','; report << momenta[point][a]; }
            report << "],\"radical_ranks\":[16,16,16],\"seed_ranks\":[84,84,84],\"mutation_residuals\":"
                   << summaries[point].mutation_bad << ",\"max_abs_seed\":" << summaries[point].max_seed << '}';
        }
        report << "],\"global_quadratic_coefficients\":" << 66*FORMS*PAIRS
               << ",\"global_quadratic_residuals\":0,\"global_quadratic_mutation_residuals\":"
               << preliminary.quadratic_mutation_bad
               << ",\"differential_residuals\":0,\"chart_residuals\":0,\"overlap_residuals\":0,"
                  "\"scope\":\"Complete polynomial four-form seed identity and its polynomial potential modulo p^2, plus four null-fibre rank and two-chart checks. Not the full scalar comparison or a source gauge resolution.\"}\n";
        report.close();
        if (!payload || !report || std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))
            throw std::runtime_error("output write");
        ck(cudaDeviceReset()); return 0;
    } catch (const std::exception& e) { fprintf(stderr,"%s\n",e.what()); return 1; }
}
