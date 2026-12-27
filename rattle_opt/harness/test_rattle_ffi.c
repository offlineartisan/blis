/* SPDX-License-Identifier: BSD-3-Clause */
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "blis.h"
#include "blis_rattle.h"

static uint64_t rng_state = 0x9e3779b97f4a7c15ULL;

static double rand_unit(void) {
    uint64_t x = rng_state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    rng_state = x;
    return ((double)((x * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0)) * 2.0 - 1.0;
}

static void ref_cdotv_ld(
    const float* xr, const float* xi,
    const float* yr, const float* yi,
    size_t n, bool conjx, bool conjy,
    long double* out_re, long double* out_im
) {
    long double ar = 0.0L, ai = 0.0L;
    for (size_t i = 0; i < n; ++i) {
        long double a = (long double)xr[i];
        long double b = conjx ? -(long double)xi[i] : (long double)xi[i];
        long double c = (long double)yr[i];
        long double d = conjy ? -(long double)yi[i] : (long double)yi[i];
        ar += a * c - b * d;
        ai += a * d + b * c;
    }
    *out_re = ar;
    *out_im = ai;
}

static void ref_zdotv_ld(
    const double* xr, const double* xi,
    const double* yr, const double* yi,
    size_t n, bool conjx, bool conjy,
    long double* out_re, long double* out_im
) {
    long double ar = 0.0L, ai = 0.0L;
    for (size_t i = 0; i < n; ++i) {
        long double a = (long double)xr[i];
        long double b = conjx ? -(long double)xi[i] : (long double)xi[i];
        long double c = (long double)yr[i];
        long double d = conjy ? -(long double)yi[i] : (long double)yi[i];
        ar += a * c - b * d;
        ai += a * d + b * c;
    }
    *out_re = ar;
    *out_im = ai;
}

static int check_cdotv_case(size_t n, bool conjx, bool conjy) {
    size_t alloc_n = n > 0 ? n : 1;
    float* xr = calloc(alloc_n, sizeof(float));
    float* xi = calloc(alloc_n, sizeof(float));
    float* yr = calloc(alloc_n, sizeof(float));
    float* yi = calloc(alloc_n, sizeof(float));
    scomplex* x = calloc(alloc_n, sizeof(scomplex));
    scomplex* y = calloc(alloc_n, sizeof(scomplex));

    rng_state = 0x1111222233334444ULL + (uint64_t)n * 17ULL + (conjx ? 3ULL : 0ULL) + (conjy ? 7ULL : 0ULL);
    for (size_t i = 0; i < n; ++i) {
        xr[i] = (float)rand_unit();
        xi[i] = (float)rand_unit();
        yr[i] = (float)rand_unit();
        yi[i] = (float)rand_unit();
        x[i].real = xr[i];
        x[i].imag = xi[i];
        y[i].real = yr[i];
        y[i].imag = yi[i];
    }

    float base_out[2] = { -1.0f, -1.0f };
    float opt_out[2]  = { -1.0f, -1.0f };
    int32_t rc_b = blis_rattle_cdotv_base(xr, alloc_n, xi, alloc_n, yr, alloc_n, yi, alloc_n, n, conjx, conjy, base_out, 2);
    int32_t rc_o = blis_rattle_cdotv_opt (xr, alloc_n, xi, alloc_n, yr, alloc_n, yi, alloc_n, n, conjx, conjy, opt_out,  2);

    scomplex blis_rho = { -1.0f, -1.0f };
    bli_cdotv(
        conjx ? BLIS_CONJUGATE : BLIS_NO_CONJUGATE,
        conjy ? BLIS_CONJUGATE : BLIS_NO_CONJUGATE,
        (dim_t)n, x, 1, y, 1, &blis_rho
    );

    long double ref_re = 0.0L, ref_im = 0.0L;
    ref_cdotv_ld(xr, xi, yr, yi, n, conjx, conjy, &ref_re, &ref_im);

    double scale = (double)(n > 0 ? n : 1);
    double tol = 1e-5 * scale + 1e-6;
    if (n == 0) tol = 0.0;

    int fail = 0;
    if (rc_b != 0 || rc_o != 0) {
        fprintf(stderr, "FAIL cdotv n=%zu rc_b=%d rc_o=%d\n", n, rc_b, rc_o);
        fail = 1;
    }
    double err_bo = fmax(fabs((double)base_out[0] - (double)opt_out[0]), fabs((double)base_out[1] - (double)opt_out[1]));
    double err_blis = fmax(fabs((double)blis_rho.real - (double)ref_re), fabs((double)blis_rho.imag - (double)ref_im));
    double err_opt = fmax(fabs((double)opt_out[0] - (double)ref_re), fabs((double)opt_out[1] - (double)ref_im));
    if (err_bo > tol || err_blis > tol || err_opt > tol) {
        fprintf(stderr, "FAIL cdotv n=%zu conj=(%d,%d) err_bo=%.3e err_blis=%.3e err_opt=%.3e tol=%.3e\n",
                n, conjx, conjy, err_bo, err_blis, err_opt, tol);
        fail = 1;
    }

    free(xr); free(xi); free(yr); free(yi); free(x); free(y);
    return fail;
}

static int check_zdotv_case(size_t n, bool conjx, bool conjy) {
    size_t alloc_n = n > 0 ? n : 1;
    double* xr = calloc(alloc_n, sizeof(double));
    double* xi = calloc(alloc_n, sizeof(double));
    double* yr = calloc(alloc_n, sizeof(double));
    double* yi = calloc(alloc_n, sizeof(double));
    dcomplex* x = calloc(alloc_n, sizeof(dcomplex));
    dcomplex* y = calloc(alloc_n, sizeof(dcomplex));

    rng_state = 0xaaaabbbbccccddddULL + (uint64_t)n * 29ULL + (conjx ? 5ULL : 0ULL) + (conjy ? 11ULL : 0ULL);
    for (size_t i = 0; i < n; ++i) {
        xr[i] = rand_unit();
        xi[i] = rand_unit();
        yr[i] = rand_unit();
        yi[i] = rand_unit();
        x[i].real = xr[i];
        x[i].imag = xi[i];
        y[i].real = yr[i];
        y[i].imag = yi[i];
    }

    double base_out[2] = { -1.0, -1.0 };
    double opt_out[2]  = { -1.0, -1.0 };
    int32_t rc_b = blis_rattle_zdotv_base(xr, alloc_n, xi, alloc_n, yr, alloc_n, yi, alloc_n, n, conjx, conjy, base_out, 2);
    int32_t rc_o = blis_rattle_zdotv_opt (xr, alloc_n, xi, alloc_n, yr, alloc_n, yi, alloc_n, n, conjx, conjy, opt_out,  2);

    dcomplex blis_rho = { -1.0, -1.0 };
    bli_zdotv(
        conjx ? BLIS_CONJUGATE : BLIS_NO_CONJUGATE,
        conjy ? BLIS_CONJUGATE : BLIS_NO_CONJUGATE,
        (dim_t)n, x, 1, y, 1, &blis_rho
    );

    long double ref_re = 0.0L, ref_im = 0.0L;
    ref_zdotv_ld(xr, xi, yr, yi, n, conjx, conjy, &ref_re, &ref_im);

    double scale = (double)(n > 0 ? n : 1);
    double tol = 1e-13 * scale + 1e-14;
    if (n == 0) tol = 0.0;

    int fail = 0;
    if (rc_b != 0 || rc_o != 0) {
        fprintf(stderr, "FAIL zdotv n=%zu rc_b=%d rc_o=%d\n", n, rc_b, rc_o);
        fail = 1;
    }
    double err_bo = fmax(fabs(base_out[0] - opt_out[0]), fabs(base_out[1] - opt_out[1]));
    double err_blis = fmax(fabs(blis_rho.real - (double)ref_re), fabs(blis_rho.imag - (double)ref_im));
    double err_opt = fmax(fabs(opt_out[0] - (double)ref_re), fabs(opt_out[1] - (double)ref_im));
    if (err_bo > tol || err_blis > tol || err_opt > tol) {
        fprintf(stderr, "FAIL zdotv n=%zu conj=(%d,%d) err_bo=%.3e err_blis=%.3e err_opt=%.3e tol=%.3e\n",
                n, conjx, conjy, err_bo, err_blis, err_opt, tol);
        fail = 1;
    }

    free(xr); free(xi); free(yr); free(yi); free(x); free(y);
    return fail;
}

int main(void) {
    bli_init();
    const size_t sizes[] = { 0, 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33, 63, 64, 65, 127, 1024, 4099 };
    const size_t ns = sizeof(sizes) / sizeof(sizes[0]);
    int fails = 0;
    int total = 0;
    for (size_t si = 0; si < ns; ++si) {
        for (int cx = 0; cx < 2; ++cx) {
            for (int cy = 0; cy < 2; ++cy) {
                fails += check_cdotv_case(sizes[si], cx != 0, cy != 0);
                fails += check_zdotv_case(sizes[si], cx != 0, cy != 0);
                total += 2;
            }
        }
    }

    /* Check slice-length guard returns -1 */
    float dummy_f[2] = { 0 };
    double dummy_d[2] = { 0 };
    if (blis_rattle_cdotv_base(dummy_f, 1, dummy_f, 1, dummy_f, 1, dummy_f, 1, 2, false, false, dummy_f, 2) != -1) fails++;
    if (blis_rattle_cdotv_opt (dummy_f, 2, dummy_f, 2, dummy_f, 2, dummy_f, 2, 2, false, false, dummy_f, 1) != -1) fails++;
    if (blis_rattle_zdotv_base(dummy_d, 1, dummy_d, 1, dummy_d, 1, dummy_d, 1, 2, false, false, dummy_d, 2) != -1) fails++;
    if (blis_rattle_zdotv_opt (dummy_d, 2, dummy_d, 2, dummy_d, 2, dummy_d, 2, 2, false, false, dummy_d, 1) != -1) fails++;

    if (fails == 0) {
        printf("PASS: %d/ %d FFI parity cases + 4 guard checks passed\n", total, total);
        return 0;
    }
    fprintf(stderr, "FAIL: %d failures\n", fails);
    return 1;
}
