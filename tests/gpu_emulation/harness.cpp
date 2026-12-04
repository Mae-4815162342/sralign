// Host emulation of the CUDA kernel: compiles src/gpu/kernels.cu with g++ and runs
// every "thread" sequentially. Used by tests/gpu_parity.rs to check that the GPU
// kernel computes exactly the same scores as the Rust CPU implementation.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>

struct emu_dim3 { unsigned x, y, z; };
static emu_dim3 threadIdx, blockIdx, blockDim;
#define __global__
#define __device__
#define __forceinline__ inline
#define __restrict__
#include "../../src/gpu/kernels.cu"

template <typename T> static std::vector<T> section(FILE* f) {
    uint64_t n = 0;
    if (fread(&n, 8, 1, f) != 1) { fprintf(stderr, "truncated input\n"); exit(2); }
    std::vector<T> v(n / sizeof(T));
    if (n && fread(v.data(), 1, n, f) != n) { fprintf(stderr, "truncated section\n"); exit(2); }
    return v;
}

int main(int argc, char** argv) {
    if (argc != 3) { fprintf(stderr, "usage: harness in.bin out.bin\n"); return 2; }
    FILE* f = fopen(argv[1], "rb");
    auto reads = section<u8>(f);
    auto quals = section<u8>(f);
    auto read_off = section<u64>(f);
    auto read_len = section<int>(f);
    auto refpack = section<u64>(f);
    auto job_read = section<unsigned int>(f);
    auto job_nib = section<u64>(f);
    auto job_clen = section<long long>(f);
    auto job_ws = section<long long>(f);
    auto job_w = section<int>(f);
    auto mm = section<int>(f);
    auto prm_v = section<int>(f);
    fclose(f);
    DpParams prm;
    prm.ma = prm_v[0]; prm.np = prm_v[1]; prm.rdg_open = prm_v[2]; prm.rdg_ext = prm_v[3];
    prm.rfg_open = prm_v[4]; prm.rfg_ext = prm_v[5]; prm.gbar = prm_v[6]; prm.local = prm_v[7];
    int n = (int)job_read.size();
    std::vector<int> score(n), end(n);
    blockDim.x = 128;
    for (unsigned b = 0; b * 128u < (unsigned)n; b++) {
        blockIdx.x = b;
        for (unsigned t = 0; t < 128; t++) {
            threadIdx.x = t;
            banded_dp_score(reads.data(), quals.data(), read_off.data(), read_len.data(), refpack.data(),
                            job_read.data(), job_nib.data(), job_clen.data(), job_ws.data(), job_w.data(),
                            mm.data(), prm, n, score.data(), end.data());
        }
    }
    FILE* o = fopen(argv[2], "wb");
    fwrite(score.data(), 4, n, o);
    fwrite(end.data(), 4, n, o);
    fclose(o);
    return 0;
}
