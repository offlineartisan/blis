#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "blis.h"

static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

static uint64_t rng_state = 0x9e3779b97f4a7c15ULL;
static double rand_unit(void) {
    uint64_t x = rng_state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    rng_state = x;
    return ((double)((x * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0)) * 2.0 - 1.0;
}

static int cmp_double(const void* a, const void* b) {
    double da = *(const double*)a;
    double db = *(const double*)b;
    return (da > db) - (da < db);
}

static void bench_cdotv(const char* label, conj_t conjx, conj_t conjy, dim_t n, inc_t incx, inc_t incy, int reps, int rounds) {
    size_t nx = (size_t)(n > 0 ? (n - 1) * (incx < 0 ? -incx : incx) + 1 : 1);
    size_t ny = (size_t)(n > 0 ? (n - 1) * (incy < 0 ? -incy : incy) + 1 : 1);
    scomplex* x = aligned_alloc(64, ((nx * sizeof(scomplex)) + 63) & ~(size_t)63);
    scomplex* y = aligned_alloc(64, ((ny * sizeof(scomplex)) + 63) & ~(size_t)63);
    rng_state = 0x123456789abcdef0ULL + (uint64_t)n;
    for (size_t i = 0; i < nx; ++i) {
        x[i].real = (float)rand_unit();
        x[i].imag = (float)rand_unit();
    }
    for (size_t i = 0; i < ny; ++i) {
        y[i].real = (float)rand_unit();
        y[i].imag = (float)rand_unit();
    }
    scomplex rho = {0.0f, 0.0f};
    const scomplex* xp = incx < 0 ? x + (nx - 1) : x;
    const scomplex* yp = incy < 0 ? y + (ny - 1) : y;

    // Warmup
    for (int w = 0; w < 5; ++w) {
        bli_cdotv(conjx, conjy, n, x, incx, y, incy, &rho);
    }
    double* times = malloc((size_t)rounds * sizeof(double));
    double sink_re = 0.0, sink_im = 0.0;
    for (int r = 0; r < rounds; ++r) {
        double t0 = now_ns();
        for (int k = 0; k < reps; ++k) {
            bli_cdotv(conjx, conjy, n, x, incx, y, incy, &rho);
            sink_re += rho.real;
            sink_im += rho.imag;
        }
        double t1 = now_ns();
        times[r] = (t1 - t0) / (double)reps;
    }
    (void)xp; (void)yp;
    qsort(times, (size_t)rounds, sizeof(double), cmp_double);
    double med = times[rounds / 2];
    printf("CDOTV %-18s n=%7lld inc=(%lld,%lld) med=%10.1f ns rho=(%+.6e,%+.6e) sink=%+.2e\n",
           label, (long long)n, (long long)incx, (long long)incy, med,
           (double)rho.real, (double)rho.imag, sink_re + sink_im);
    free(times);
    free(x);
    free(y);
}

static void bench_zdotv(const char* label, conj_t conjx, conj_t conjy, dim_t n, inc_t incx, inc_t incy, int reps, int rounds) {
    size_t nx = (size_t)(n > 0 ? (n - 1) * (incx < 0 ? -incx : incx) + 1 : 1);
    size_t ny = (size_t)(n > 0 ? (n - 1) * (incy < 0 ? -incy : incy) + 1 : 1);
    dcomplex* x = aligned_alloc(64, ((nx * sizeof(dcomplex)) + 63) & ~(size_t)63);
    dcomplex* y = aligned_alloc(64, ((ny * sizeof(dcomplex)) + 63) & ~(size_t)63);
    rng_state = 0xfedcba9876543210ULL + (uint64_t)n;
    for (size_t i = 0; i < nx; ++i) {
        x[i].real = rand_unit();
        x[i].imag = rand_unit();
    }
    for (size_t i = 0; i < ny; ++i) {
        y[i].real = rand_unit();
        y[i].imag = rand_unit();
    }
    dcomplex rho = {0.0, 0.0};

    for (int w = 0; w < 5; ++w) {
        bli_zdotv(conjx, conjy, n, x, incx, y, incy, &rho);
    }
    double* times = malloc((size_t)rounds * sizeof(double));
    double sink_re = 0.0, sink_im = 0.0;
    for (int r = 0; r < rounds; ++r) {
        double t0 = now_ns();
        for (int k = 0; k < reps; ++k) {
            bli_zdotv(conjx, conjy, n, x, incx, y, incy, &rho);
            sink_re += rho.real;
            sink_im += rho.imag;
        }
        double t1 = now_ns();
        times[r] = (t1 - t0) / (double)reps;
    }
    qsort(times, (size_t)rounds, sizeof(double), cmp_double);
    double med = times[rounds / 2];
    printf("ZDOTV %-18s n=%7lld inc=(%lld,%lld) med=%10.1f ns rho=(%+.12e,%+.12e) sink=%+.2e\n",
           label, (long long)n, (long long)incx, (long long)incy, med,
           rho.real, rho.imag, sink_re + sink_im);
    free(times);
    free(x);
    free(y);
}

int main(void) {
    bli_init();
    const int rounds = 25;
    bench_cdotv("noconj_u_1k",   BLIS_NO_CONJUGATE, BLIS_NO_CONJUGATE, 1024,   1, 1, 2000, rounds);
    bench_cdotv("conjx_u_1k",    BLIS_CONJUGATE,    BLIS_NO_CONJUGATE, 1024,   1, 1, 2000, rounds);
    bench_cdotv("noconj_u_16k",  BLIS_NO_CONJUGATE, BLIS_NO_CONJUGATE, 16384,  1, 1, 200,  rounds);
    bench_cdotv("conjx_u_16k",   BLIS_CONJUGATE,    BLIS_NO_CONJUGATE, 16384,  1, 1, 200,  rounds);
    bench_cdotv("conjy_u_16k",   BLIS_NO_CONJUGATE, BLIS_CONJUGATE,    16384,  1, 1, 200,  rounds);
    bench_cdotv("noconj_u_256k", BLIS_NO_CONJUGATE, BLIS_NO_CONJUGATE, 262144, 1, 1, 20,   rounds);
    bench_cdotv("noconj_s2_16k", BLIS_NO_CONJUGATE, BLIS_NO_CONJUGATE, 16384,  2, 3, 200,  rounds);

    bench_zdotv("noconj_u_1k",   BLIS_NO_CONJUGATE, BLIS_NO_CONJUGATE, 1024,   1, 1, 2000, rounds);
    bench_zdotv("conjx_u_1k",    BLIS_CONJUGATE,    BLIS_NO_CONJUGATE, 1024,   1, 1, 2000, rounds);
    bench_zdotv("noconj_u_16k",  BLIS_NO_CONJUGATE, BLIS_NO_CONJUGATE, 16384,  1, 1, 200,  rounds);
    bench_zdotv("conjx_u_16k",   BLIS_CONJUGATE,    BLIS_NO_CONJUGATE, 16384,  1, 1, 200,  rounds);
    bench_zdotv("conjy_u_16k",   BLIS_NO_CONJUGATE, BLIS_CONJUGATE,    16384,  1, 1, 200,  rounds);
    bench_zdotv("noconj_u_256k", BLIS_NO_CONJUGATE, BLIS_NO_CONJUGATE, 262144, 1, 1, 20,   rounds);
    bench_zdotv("noconj_s2_16k", BLIS_NO_CONJUGATE, BLIS_NO_CONJUGATE, 16384,  2, 3, 200,  rounds);
    return 0;
}
