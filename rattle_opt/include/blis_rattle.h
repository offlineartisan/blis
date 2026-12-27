/* SPDX-License-Identifier: BSD-3-Clause */
#ifndef BLIS_RATTLE_H
#define BLIS_RATTLE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Exported C ABI for the proved Rattle complex dot-product kernels
 * (`blis_base` and `blis_opt`).
 *
 * Preconditions for all functions:
 * - `xr_ptr`, `xi_ptr`, `yr_ptr`, `yi_ptr` are non-NULL pointers to contiguous
 *   arrays of at least `n` elements (`xr_len >= n`, `xi_len >= n`,
 *   `yr_len >= n`, `yi_len >= n`).
 * - `out_ptr` is non-NULL, non-aliasing with all input slices, and has
 *   `out_len >= 2`. `out_ptr[0]` receives the real part and `out_ptr[1]`
 *   receives the imaginary part.
 * - Returns 0 on success, -1 if any slice length precondition fails.
 */

int32_t blis_rattle_cdotv_base(
    const float* xr_ptr, size_t xr_len,
    const float* xi_ptr, size_t xi_len,
    const float* yr_ptr, size_t yr_len,
    const float* yi_ptr, size_t yi_len,
    size_t n,
    bool conjx,
    bool conjy,
    float* out_ptr, size_t out_len
);

int32_t blis_rattle_cdotv_opt(
    const float* xr_ptr, size_t xr_len,
    const float* xi_ptr, size_t xi_len,
    const float* yr_ptr, size_t yr_len,
    const float* yi_ptr, size_t yi_len,
    size_t n,
    bool conjx,
    bool conjy,
    float* out_ptr, size_t out_len
);

int32_t blis_rattle_zdotv_base(
    const double* xr_ptr, size_t xr_len,
    const double* xi_ptr, size_t xi_len,
    const double* yr_ptr, size_t yr_len,
    const double* yi_ptr, size_t yi_len,
    size_t n,
    bool conjx,
    bool conjy,
    double* out_ptr, size_t out_len
);

int32_t blis_rattle_zdotv_opt(
    const double* xr_ptr, size_t xr_len,
    const double* xi_ptr, size_t xi_len,
    const double* yr_ptr, size_t yr_len,
    const double* yi_ptr, size_t yi_len,
    size_t n,
    bool conjx,
    bool conjy,
    double* out_ptr, size_t out_len
);

#ifdef __cplusplus
}
#endif

#endif /* BLIS_RATTLE_H */
