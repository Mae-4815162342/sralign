// sralign CUDA kernels (compiled at runtime with NVRTC).
//
// banded_dp_score: one thread per extension job. Mirrors `dp::run::<false>` in
// src/dp.rs exactly (same recurrences, same tie-breaking), so GPU and CPU produce
// identical scores. The packed reference (4 bits/base, chromosome coordinates) lives
// on the device for the whole run; each job only carries a window descriptor.
//
// The file is also compiled on the host by tests/gpu_emulation (g++) to check
// parity without a GPU, hence the plain C subset used here.

#define SRA_MAXW 64
#define SRA_MAXBW (2 * SRA_MAXW + 1)
#define SRA_NEG (-(1 << 29))
#define SRA_OOB_PEN 10000

typedef unsigned char u8;
typedef unsigned long long u64;

struct DpParams {
    int ma;
    int np;
    int rdg_open;
    int rdg_ext;
    int rfg_open;
    int rfg_ext;
    int gbar;
    int local;
};

__device__ __forceinline__ u8 ref_code(const u64* refpack, u64 nib_off, long long clen, long long p) {
    if (p < 0 || p >= clen) return 5;
    u64 o = nib_off + (u64)p;
    return (u8)((refpack[o >> 4] >> ((o & 15ULL) * 4ULL)) & 15ULL);
}

extern "C" __global__ void banded_dp_score(
    const u8* __restrict__ reads,       // encoded reads (0..4), both strands
    const u8* __restrict__ quals,       // phred qualities (0..63)
    const u64* __restrict__ read_off,   // per read-strand offset into reads/quals
    const int* __restrict__ read_len,   // per read-strand length
    const u64* __restrict__ refpack,    // 4-bit packed reference
    const unsigned int* __restrict__ job_read,   // read-strand index per job
    const u64* __restrict__ job_nib,    // chromosome nibble offset per job
    const long long* __restrict__ job_clen,      // chromosome length per job
    const long long* __restrict__ job_ws,        // window start per job
    const int* __restrict__ job_w,      // band half-width per job
    const int* __restrict__ mm_table,   // mismatch penalty by quality [64]
    struct DpParams prm,
    int n_jobs,
    int* __restrict__ out_score,
    int* __restrict__ out_end)
{
    int jid = blockIdx.x * blockDim.x + threadIdx.x;
    if (jid >= n_jobs) return;
    int H[SRA_MAXBW];
    int F[SRA_MAXBW];
    unsigned int rs = job_read[jid];
    const u8* rd = reads + read_off[rs];
    const u8* qu = quals + read_off[rs];
    int m = read_len[rs];
    int w = job_w[jid];
    if (w > SRA_MAXW) w = SRA_MAXW;
    int bw = 2 * w + 1;
    u64 nib = job_nib[jid];
    long long clen = job_clen[jid];
    long long ws = job_ws[jid];
    int rdg_oe = prm.rdg_open + prm.rdg_ext;
    int rfg_oe = prm.rfg_open + prm.rfg_ext;
    int gbar = prm.gbar;
    for (int k = 0; k < bw; k++) { H[k] = 0; F[k] = SRA_NEG; }
    int best = SRA_NEG, best_i = 0, best_k = 0;
    for (int i = 1; i <= m; i++) {
        u8 rc = rd[i - 1];
        int q = qu[i - 1]; if (q > 63) q = 63;
        int mm = mm_table[q];
        int e_ok = (i >= gbar) && (i + gbar <= m);
        int f_ok = (i - 1 >= gbar) && (i - 1 + gbar < m);
        int e = SRA_NEG;
        int h_left = SRA_NEG;
        // In-place row update: H[k] holds row i-1 until overwritten; we need
        // H_prev[k] (diag) and H_prev[k+1], F_prev[k+1] (up), which are still
        // unmodified when processing k in increasing order.
        for (int k = 0; k < bw; k++) {
            int j = i + k;
            u8 g = ref_code(refpack, nib, clen, ws + (long long)(j - 1));
            int s;
            if (g == 5) s = -SRA_OOB_PEN;
            else if (rc >= 4 || g >= 4) s = -prm.np;
            else if (rc == g) s = prm.ma;
            else s = -mm;
            int diag = H[k] + s;
            if (e_ok && k > 0) {
                int open = h_left - rdg_oe;
                int ext = e - prm.rdg_ext;
                e = ext > open ? ext : open;
            } else {
                e = SRA_NEG;
            }
            int f;
            if (f_ok && k + 1 < bw) {
                int open = H[k + 1] - rfg_oe;
                int ext = F[k + 1] - prm.rfg_ext;
                f = ext > open ? ext : open;
            } else {
                f = SRA_NEG;
            }
            int h = diag;
            if (e > h) h = e;
            if (f > h) h = f;
            if (prm.local && h <= 0) h = 0;
            if (h < SRA_NEG) h = SRA_NEG;
            H[k] = h;
            F[k] = f;
            h_left = h;
            if (prm.local && h > best) { best = h; best_i = i; best_k = k; }
        }
    }
    if (!prm.local) {
        for (int k = 0; k < bw; k++) {
            if (H[k] > best) { best = H[k]; best_k = k; }
        }
        best_i = m;
    }
    if (best <= SRA_NEG / 2) {
        out_score[jid] = SRA_NEG;
        out_end[jid] = -1;
    } else {
        out_score[jid] = best;
        out_end[jid] = best_i + best_k;
    }
}
