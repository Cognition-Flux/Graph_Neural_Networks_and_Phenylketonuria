// Coordinate hit-and-run on {S v = 0, l <= v <= u}, eight chains side by side (AVX2 and FMA).
//
// A direction moves a few groups of proportional fluxes. For each one the kernel finds the chord of every chain and jumps to a
// uniform point of it. Directions come in `bases` of d vectors; a sweep goes through one basis, in a new random order.
// The order matters: with a fixed one the slack that a move leaves is taken by the next flux in the list, as on a conveyor belt, and
// sums over long stretches of the list mix hundreds of times slower than any single flux.
//
//   x     groups x 8, the state; updated in place
//   seq   the basis of every sweep
//   ptr   first entry of every direction (bases * d + 1); mid: its first negative entry; positive entries come first
//   idx   group of every entry; val: its coefficient
//   lu    groups x 2: lower and upper limit
//   st    states of the random numbers (xorshift64*): one per chain, and a ninth for the order
//   order room for d positions; what it holds does not matter
//
// Compiled by kernel.py with -ffp-contract=off, so that the Numba version gives the same bits.
#include <immintrin.h>
#include <cmath>
#include <cstdint>

static inline double uniform(uint64_t &z) {
    z ^= z >> 12;
    z ^= z << 25;
    z ^= z >> 27;
    return static_cast<double>((z * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
}

static inline void shuffle(int64_t *order, int64_t d, uint64_t &z) {
    for (int64_t i = d - 1; i > 0; i--) {
        int64_t j = static_cast<int64_t>(uniform(z) * static_cast<double>(i + 1));
        if (j > i) j = i;
        const int64_t t = order[i];
        order[i] = order[j];
        order[j] = t;
    }
}

extern "C" int64_t kernel_version() { return 2; }

extern "C" void sweeps(double *x, const int64_t *seq, int64_t nseq, int64_t d, const int64_t *ptr, const int64_t *mid,
                       const uint32_t *idx, const double *val, const double *lu, uint64_t *st, int64_t *order) {
    for (int64_t i = 0; i < d; i++) order[i] = i;
    for (int64_t q = 0; q < nseq; q++) {
        shuffle(order, d, st[8]);
        for (int64_t o = 0; o < d; o++) {
            const int64_t j = seq[q] * d + order[o];
            const int64_t a0 = ptr[j], am = mid[j], a1 = ptr[j + 1];
            __m256d hi0 = _mm256_set1_pd(1e300), hi1 = hi0, lo0 = _mm256_set1_pd(-1e300), lo1 = lo0;
            for (int64_t p = a0; p < a1; p++) {
                const int64_t i = idx[p];
                const bool negative = p >= am;
                const __m256d inverse = _mm256_set1_pd(1.0 / val[p]);
                const __m256d far = _mm256_broadcast_sd(lu + 2 * i + (negative ? 0 : 1));
                const __m256d near = _mm256_broadcast_sd(lu + 2 * i + (negative ? 1 : 0));
                const __m256d x0 = _mm256_loadu_pd(x + 8 * i), x1 = _mm256_loadu_pd(x + 8 * i + 4);
                hi0 = _mm256_min_pd(_mm256_mul_pd(_mm256_sub_pd(far, x0), inverse), hi0);
                hi1 = _mm256_min_pd(_mm256_mul_pd(_mm256_sub_pd(far, x1), inverse), hi1);
                lo0 = _mm256_max_pd(_mm256_mul_pd(_mm256_sub_pd(near, x0), inverse), lo0);
                lo1 = _mm256_max_pd(_mm256_mul_pd(_mm256_sub_pd(near, x1), inverse), lo1);
            }
            alignas(32) double r[8];
            for (int k = 0; k < 8; k++) r[k] = uniform(st[k]);
            __m256d t0 = _mm256_add_pd(lo0, _mm256_mul_pd(_mm256_sub_pd(hi0, lo0), _mm256_load_pd(r)));
            __m256d t1 = _mm256_add_pd(lo1, _mm256_mul_pd(_mm256_sub_pd(hi1, lo1), _mm256_load_pd(r + 4)));
            t0 = _mm256_and_pd(t0, _mm256_cmp_pd(hi0, lo0, _CMP_GT_OQ));    // an empty chord (rounding): stay
            t1 = _mm256_and_pd(t1, _mm256_cmp_pd(hi1, lo1, _CMP_GT_OQ));
            for (int64_t p = a0; p < a1; p++) {
                double *y = x + 8 * static_cast<int64_t>(idx[p]);
                const __m256d w = _mm256_broadcast_sd(val + p);
                _mm256_storeu_pd(y, _mm256_fmadd_pd(t0, w, _mm256_loadu_pd(y)));
                _mm256_storeu_pd(y + 4, _mm256_fmadd_pd(t1, w, _mm256_loadu_pd(y + 4)));
            }
        }
    }
}

// The same with a cap on the weighted total flux: sum weight |x| <= cap. Along a direction the total is convex and piecewise
// linear, so Newton steps from outside fall monotonically on the end of the chord; no sorting of breakpoints.
extern "C" void sweeps_capped(double *x, const int64_t *seq, int64_t nseq, int64_t d, const int64_t *ptr, const int64_t *mid,
                              const uint32_t *idx, const double *val, const double *lu, uint64_t *st, int64_t *order,
                              const double *weight, double cap, int64_t n) {
    alignas(32) double total[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    for (int64_t i = 0; i < n; i++)
        for (int k = 0; k < 8; k++) total[k] += weight[i] * std::fabs(x[8 * i + k]);
    const __m256d sign = _mm256_set1_pd(-0.0), zero = _mm256_setzero_pd();
    for (int64_t i = 0; i < d; i++) order[i] = i;
    for (int64_t q = 0; q < nseq; q++) {
        shuffle(order, d, st[8]);
        for (int64_t o = 0; o < d; o++) {
            const int64_t j = seq[q] * d + order[o];
            const int64_t a0 = ptr[j], am = mid[j], a1 = ptr[j + 1];
            __m256d hi[2], lo[2];
            hi[0] = hi[1] = _mm256_set1_pd(1e300);
            lo[0] = lo[1] = _mm256_set1_pd(-1e300);
            for (int64_t p = a0; p < a1; p++) {
                const int64_t i = idx[p];
                const bool negative = p >= am;
                const __m256d inverse = _mm256_set1_pd(1.0 / val[p]);
                const __m256d far = _mm256_broadcast_sd(lu + 2 * i + (negative ? 0 : 1));
                const __m256d near = _mm256_broadcast_sd(lu + 2 * i + (negative ? 1 : 0));
                for (int b = 0; b < 2; b++) {
                    const __m256d y = _mm256_loadu_pd(x + 8 * i + 4 * b);
                    hi[b] = _mm256_min_pd(_mm256_mul_pd(_mm256_sub_pd(far, y), inverse), hi[b]);
                    lo[b] = _mm256_max_pd(_mm256_mul_pd(_mm256_sub_pd(near, y), inverse), lo[b]);
                }
            }
            alignas(32) double r[8], room[8], change[8];
            for (int k = 0; k < 8; k++) {
                r[k] = uniform(st[k]);
                room[k] = cap - total[k] > 0 ? cap - total[k] : 0.0;
            }
            for (int b = 0; b < 2; b++) {
                const __m256d R = _mm256_load_pd(room + 4 * b);
                __m256d H = hi[b], L = lo[b];
                for (int step = 0; step < 200; step++) {
                    __m256d fh = zero, sh = zero, fl = zero, sl = zero, size = zero;   // growth of the total and its slope
                    for (int64_t p = a0; p < a1; p++) {
                        const int64_t i = idx[p];
                        const __m256d a = _mm256_broadcast_sd(val + p), w = _mm256_broadcast_sd(weight + i);
                        const __m256d wa = _mm256_mul_pd(w, a), y0 = _mm256_loadu_pd(x + 8 * i + 4 * b);
                        const __m256d m0 = _mm256_andnot_pd(sign, y0);
                        __m256d y = _mm256_fmadd_pd(H, a, y0);
                        fh = _mm256_fmadd_pd(w, _mm256_sub_pd(_mm256_andnot_pd(sign, y), m0), fh);
                        sh = _mm256_add_pd(sh, _mm256_xor_pd(wa, _mm256_and_pd(y, sign)));
                        y = _mm256_fmadd_pd(L, a, y0);
                        fl = _mm256_fmadd_pd(w, _mm256_sub_pd(_mm256_andnot_pd(sign, y), m0), fl);
                        sl = _mm256_add_pd(sl, _mm256_xor_pd(wa, _mm256_and_pd(y, sign)));
                        size = _mm256_fmadd_pd(w, m0, size);
                    }
                    const __m256d noise = _mm256_fmadd_pd(_mm256_set1_pd(1e-13), size, _mm256_mul_pd(_mm256_set1_pd(1e-11), R));
                    const __m256d limit = _mm256_add_pd(R, noise);
                    const __m256d outH = _mm256_and_pd(_mm256_cmp_pd(fh, limit, _CMP_GT_OQ), _mm256_cmp_pd(H, zero, _CMP_GT_OQ));
                    const __m256d outL = _mm256_and_pd(_mm256_cmp_pd(fl, limit, _CMP_GT_OQ), _mm256_cmp_pd(L, zero, _CMP_LT_OQ));
                    if (!(_mm256_movemask_pd(outH) | _mm256_movemask_pd(outL))) break;
                    H = _mm256_blendv_pd(H, _mm256_max_pd(zero, _mm256_sub_pd(H, _mm256_div_pd(_mm256_sub_pd(fh, R), sh))), outH);
                    L = _mm256_blendv_pd(L, _mm256_min_pd(zero, _mm256_sub_pd(L, _mm256_div_pd(_mm256_sub_pd(fl, R), sl))), outL);
                }
                __m256d t = _mm256_add_pd(L, _mm256_mul_pd(_mm256_sub_pd(H, L), _mm256_load_pd(r + 4 * b)));
                t = _mm256_and_pd(t, _mm256_cmp_pd(H, L, _CMP_GT_OQ));
                __m256d f = zero;
                for (int64_t p = a0; p < a1; p++) {
                    const int64_t i = idx[p];
                    double *y = x + 8 * i + 4 * b;
                    const __m256d old = _mm256_loadu_pd(y), now = _mm256_fmadd_pd(t, _mm256_broadcast_sd(val + p), old);
                    _mm256_storeu_pd(y, now);
                    f = _mm256_fmadd_pd(_mm256_broadcast_sd(weight + i),
                                        _mm256_sub_pd(_mm256_andnot_pd(sign, now), _mm256_andnot_pd(sign, old)), f);
                }
                _mm256_store_pd(change + 4 * b, f);
            }
            for (int k = 0; k < 8; k++) total[k] += change[k];
        }
    }
}
