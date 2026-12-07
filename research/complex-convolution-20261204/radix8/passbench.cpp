// Cycles per complex point-level of one in-cache pass: radix-4 (current shape) vs radix-8,
// each with plain adds or with part of the adds moved to the FMA pipes (Zen 3: FADD on two
// pipes, FMA/FMUL on the other two). Split re/im vectors of 4 doubles, shear rotations.
// Usage: passbench VARIANT M S REPS   (M vpoints in the buffer, S = stride in vpoints)
#include <immintrin.h>
#include <x86intrin.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
struct vp { __m256d re, im; };
static __m256d ONE;
#define FA(x, y) (BAL ? _mm256_fmadd_pd(x, ONE, y) : _mm256_add_pd(x, y))
#define FS(x, y) (BAL ? _mm256_fnmadd_pd(y, ONE, x) : _mm256_sub_pd(x, y))
template<bool BAL> static inline vp add(vp a, vp b) { return {_mm256_add_pd(a.re, b.re), _mm256_add_pd(a.im, b.im)}; }
template<bool BAL> static inline vp sub(vp a, vp b) { return {_mm256_sub_pd(a.re, b.re), _mm256_sub_pd(a.im, b.im)}; }
template<bool BAL> static inline vp addf(vp a, vp b) { return {FA(a.re, b.re), FA(a.im, b.im)}; }
template<bool BAL> static inline vp subf(vp a, vp b) { return {FS(a.re, b.re), FS(a.im, b.im)}; }
// a + i b, a - i b
template<bool BAL> static inline vp addi(vp a, vp b) { return {_mm256_sub_pd(a.re, b.im), _mm256_add_pd(a.im, b.re)}; }
template<bool BAL> static inline vp subi(vp a, vp b) { return {_mm256_add_pd(a.re, b.im), _mm256_sub_pd(a.im, b.re)}; }
template<bool BAL> static inline vp addif(vp a, vp b) { return {FS(a.re, b.im), FA(a.im, b.re)}; }
template<bool BAL> static inline vp subif(vp a, vp b) { return {FA(a.re, b.im), FS(a.im, b.re)}; }
static inline vp rot(vp z, __m256d s, __m256d t) {
    __m256d x = _mm256_fnmadd_pd(t, z.im, z.re);
    __m256d y = _mm256_fmadd_pd(s, x, z.im);
    return {_mm256_fnmadd_pd(t, y, x), y};
}
static const double R2 = 0.70710678118654752440;
// z * e^{i pi/4}, z * e^{3 i pi/4}: multiplies only
static inline vp w8(vp z, __m256d c) { __m256d a = _mm256_mul_pd(z.im, c); return {_mm256_fmsub_pd(z.re, c, a), _mm256_fmadd_pd(z.re, c, a)}; }
static inline vp w83(vp z, __m256d c) { __m256d a = _mm256_mul_pd(z.re, c); return {_mm256_fnmsub_pd(z.im, c, a), _mm256_fmsub_pd(z.im, c, a)}; }

template<bool BAL>
static void pass4(vp* x, size_t M, size_t S, const double* tw) {
    for (size_t g = 0; g < M; g += 4 * S, tw += 6) {
        __m256d s1 = _mm256_broadcast_sd(tw), t1 = _mm256_broadcast_sd(tw + 1), s2 = _mm256_broadcast_sd(tw + 2),
                t2 = _mm256_broadcast_sd(tw + 3), s3 = _mm256_broadcast_sd(tw + 4), t3 = _mm256_broadcast_sd(tw + 5);
        vp *p = x + g;
        for (size_t j = 0; j < S; j++) {
            vp A = p[j], B = rot(p[j + S], s1, t1), C = rot(p[j + 2 * S], s2, t2), D = rot(p[j + 3 * S], s3, t3);
            vp AC = addf<BAL>(A, C), aC = sub<BAL>(A, C), BD = addf<BAL>(B, D), bD = sub<BAL>(B, D);
            p[j] = add<BAL>(AC, BD); p[j + S] = sub<BAL>(AC, BD);
            p[j + 2 * S] = addi<BAL>(aC, bD); p[j + 3 * S] = subi<BAL>(aC, bD);
        }
    }
}
template<bool BAL>
static void pass8(vp* x, size_t M, size_t S, const double* tw) {
    const __m256d c = _mm256_set1_pd(R2);
    for (size_t g = 0; g < M; g += 8 * S, tw += 14) {
        vp* p = x + g;
        for (size_t j = 0; j < S; j++) {
            vp X0 = p[j];
            vp X1 = rot(p[j + S], _mm256_broadcast_sd(tw), _mm256_broadcast_sd(tw + 1));
            vp X2 = rot(p[j + 2 * S], _mm256_broadcast_sd(tw + 2), _mm256_broadcast_sd(tw + 3));
            vp X3 = rot(p[j + 3 * S], _mm256_broadcast_sd(tw + 4), _mm256_broadcast_sd(tw + 5));
            vp X4 = rot(p[j + 4 * S], _mm256_broadcast_sd(tw + 6), _mm256_broadcast_sd(tw + 7));
            vp X5 = rot(p[j + 5 * S], _mm256_broadcast_sd(tw + 8), _mm256_broadcast_sd(tw + 9));
            vp X6 = rot(p[j + 6 * S], _mm256_broadcast_sd(tw + 10), _mm256_broadcast_sd(tw + 11));
            vp X7 = rot(p[j + 7 * S], _mm256_broadcast_sd(tw + 12), _mm256_broadcast_sd(tw + 13));
            vp a0 = addf<BAL>(X0, X4), b0 = subf<BAL>(X0, X4), a1 = addf<BAL>(X1, X5), b1 = w8(sub<BAL>(X1, X5), c);
            vp a2 = add<BAL>(X2, X6), b2 = sub<BAL>(X2, X6), a3 = add<BAL>(X3, X7), b3 = w83(sub<BAL>(X3, X7), c);
            // DFT4 of a and of b (b2 times i folded in)
            vp e0 = add<BAL>(a0, a2), e1 = sub<BAL>(a0, a2), e2 = add<BAL>(a1, a3), e3 = sub<BAL>(a1, a3);
            p[j] = add<BAL>(e0, e2); p[j + S] = sub<BAL>(e0, e2); p[j + 2 * S] = addif<BAL>(e1, e3); p[j + 3 * S] = subi<BAL>(e1, e3);
            vp f0 = addif<BAL>(b0, b2), f1 = subi<BAL>(b0, b2), f2 = add<BAL>(b1, b3), f3 = sub<BAL>(b1, b3);
            p[j + 4 * S] = add<BAL>(f0, f2); p[j + 5 * S] = sub<BAL>(f0, f2); p[j + 6 * S] = addi<BAL>(f1, f3); p[j + 7 * S] = subi<BAL>(f1, f3);
        }
    }
}
int main(int argc, char** argv) {
    const char* v = argv[1];
    size_t M = std::atoll(argv[2]), S = std::atoll(argv[3]), reps = std::atoll(argv[4]);
    double one = 1.0; asm volatile("" : "+m"(one)); ONE = _mm256_set1_pd(one);
    vp* x = (vp*)std::aligned_alloc(64, M * sizeof(vp));
    std::vector<double> tw(16 * M / S + 16);
    for (size_t i = 0; i + 1 < tw.size(); i += 2) { double th = 0.37 * i + 0.1; tw[i] = std::sin(th); tw[i + 1] = std::tan(th / 2); }
    for (size_t i = 0; i < M; i++) x[i] = {_mm256_set1_pd(std::cos(i)), _mm256_set1_pd(std::sin(i))};
    int r = !strcmp(v, "r4") || !strcmp(v, "r4f") ? 4 : 8;
    bool f = v[2] == 'f';
    auto run = [&] {
        if (r == 4) f ? pass4<true>(x, M, S, tw.data()) : pass4<false>(x, M, S, tw.data());
        else f ? pass8<true>(x, M, S, tw.data()) : pass8<false>(x, M, S, tw.data());
    };
    auto reset = [&] { for (size_t i = 0; i < M; i++) x[i] = {_mm256_set1_pd(std::cos(i)), _mm256_set1_pd(std::sin(i))}; };
    for (int i = 0; i < 20; i++) run();
    unsigned long long t0 = 0, t1 = 0;
    for (size_t i = 0; i < reps; i += 40) {
        reset();
        unsigned long long a = __rdtsc();
        for (int k = 0; k < 40; k++) run();
        t1 += __rdtsc() - a;
    }
    reps = (reps + 39) / 40 * 40;
    double pl = double(reps) * M * 4 * (r == 4 ? 2 : 3);
    double sum = 0; for (size_t i = 0; i < M; i++) sum += ((double*)&x[i])[0];
    std::printf("%s M=%zu S=%zu ticks/point-level %.4f  (%g)\n", v, M, S, (t1 - t0) / pl, sum);
}
