# Flow Ledger: `flame/blis`

## Environment
- Host CPU: AMD Ryzen 9 7900X3D 12-Core Processor (x86-64 Linux)
- Compiler: gcc 16.2.1
- Baseline HEAD: `1906115` (`upstream/master`)
- Effective license: BSD-3-Clause (permissive; `rattle_opt` publishable)

## Baseline Inspection
- `./configure --disable-threading auto` selects `zen4`.
- `config_registry` shows `haswell`, `skx`, `knl`, `zen`, `zen2`, `zen3`, and `zen4` all share `kernels/zen`.
- None of those configs register `BLIS_DOTV_KER` for `BLIS_SCOMPLEX` or `BLIS_DCOMPLEX`.
- Disassembly of `lib/zen4/libblis.so` confirms `bli_cdotv_zen4_ref` and `bli_zdotv_zen4_ref` use 128-bit `xmm` with per-element `vmovq`/`vinsertps` and `vmovupd`/`vmovhpd`/`vmovlpd` deinterleaving.
- Disassembly of `lib/haswell/libblis.so` confirms `bli_cdotv_haswell_ref` deinterleaves via 4x `vpermd` per 8 complex floats.

## Rattle Proofs (`rattle_opt/`)
- Reused `@rattle_dsp_proofs//dsp_core`: `add32`, `add64`, `neg32`, `neg64`, `cmac_fma32`, `cmac_fma64`, `cmac_fma_f32x8`, `cmac_fma_f64x4`, `load_f32x8`, `load_f64x4`, `dot_4way_n_eq_seq_q`, `dot8_eq_seq_q`.
- `opt/specs/Lib.antt` proves `cdotv_4way_{re,im}_eq_seq_q`, `cdotv_8way_{re,im}_eq_seq_q`, and BLIS `conjy` toggle identities over ℚ (`conjy_toggle_noconj_{re,im}_q`, `conjy_toggle_both_{re,im}_q`).
- Trust checks: `#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, 0 axioms, 0 `admit`, 0 `unsafe` blocks (`#[unsafe(no_mangle)]` export attributes only), 0 `dsp_core` duplicates (`dup_scan.py`).
- `bazel test //base:all //opt:all`: `//base:blis_base_test` PASSED (0.0s), `//opt:blis_opt_test` PASSED (0.0s).
- `bazel build //:blis_bridge //:libblis_rattle.so`: SUCCEEDED.
- Codegen audit (`objdump -d libblis_rattle.so`): `cdotv_avx2_opt` 22 `ymm`, 0 `ud2`; `zdotv_avx2_opt` 101 `ymm`, 0 `ud2`.
- Direct FFI parity (`rattle_opt/harness/test_rattle_ffi.c` vs `lib/zen4/libblis.a`): 168/168 parity cases + 4 guard checks passed.
- Planted-bug checks (Rattle):
  - Proof-level: swapped `(yr, yi)` in `cdotv_step_f32x8` -> `bazel build //opt:blis_opt` FAILED theorem check. Restored -> PASSED.
  - Test-level: dropped `conjy` toggle in `cdotv_avx2_opt` -> `//opt:blis_opt_test` panicked. Restored -> PASSED.

## Native Backport (`perf/zen-cdotv-zdotv`, commit `9597eee`)
- Added `bli_cdotv_zen_int` and `bli_zdotv_zen_int` in `kernels/zen/1/bli_dotv_zen_int.c` (`#if defined(__AVX512F__)` ZMM path with register-only SIMD reduction, `#else` AVX2+FMA YMM path, zero-branch 4x-unrolled hot loop, single-vector cleanup, scalar tail, strided fallback).
- Declared prototypes in `kernels/zen/bli_kernels_zen.h` and registered in `config/{haswell,zen,zen2,zen3,zen4}/bli_cntx_init_*.c`.
- Stack usage (`-fstack-usage`): `zen4` 48B (`cdotv`) / 48B (`zdotv`); `haswell` 64B (`cdotv`) / 32B (`zdotv`).
- Verification:
  - `zen4` `make testblas -j2 && bash blastest/check-blastest.sh`: All BLAS tests passed!
  - `haswell` `make testblas -j2 && bash blastest/check-blastest.sh`: All BLAS tests passed!
  - Edge/stride/alias/unaligned/NaN suite: 968/968 passed (`zen4`).
  - ASan + UBSan: 968/968 passed on both AVX-512F and AVX2+FMA paths.
  - Planted-bug checks (native):
    - Flipped `sr - si` -> `sr + si` in AVX-512F `cdotv` -> FAILED (`n=8 err=2.054e+00`). Restored.
    - Dropped `bli_toggle_conj(&conjx_use)` in AVX2 `zdotv` -> FAILED (`n=1 err=2.366e-01`). Restored.

## Pinned CPU-0 Interleaved Benchmarks (`taskset -c 0`, 30 rounds after warmup)
### `zen4` (default `auto` config, AVX-512F path vs `bli_{c,z}dotv_zen4_ref`)
- `CDOTV n=256`: 29.6 -> 23.0 ns (1.29x median)
- `CDOTV n=1024`: 117.2 -> 85.0 ns (1.38x median; min 113.4 -> 79.5 ns = 1.43x)
- `CDOTV n=16384`: 2457.6 -> 1979.9 ns (1.24x median)
- `CDOTV n=262144`: 35979.8 -> 32801.3 ns (1.10x median, L3-bandwidth bound)
- `ZDOTV n=256`: 57.4 -> 40.1 ns (1.43x median)
- `ZDOTV n=1024`: 240.5 -> 151.0 ns (1.59x median; min 236.7 -> 143.7 ns = 1.65x)
- `ZDOTV n=16384`: 4148.7 -> 3596.0 ns (1.15x median)

### `haswell` (AVX2+FMA path vs `bli_{c,z}dotv_haswell_ref`)
- `CDOTV n=256`: 58.2 -> 30.6 ns (1.90x median; min 55.6 -> 27.7 ns = 2.01x)
- `CDOTV n=1024`: 227.0 -> 108.0 ns (2.10x median; min 209.7 -> 92.5 ns = 2.27x)
- `CDOTV n=16384`: 5450.1 -> 2386.2 ns (2.28x median; min 3343.2 -> 2230.1 ns = 1.50x)
- `ZDOTV n=256`: 145.5 -> 93.5 ns (1.56x median; min 102.4 -> 55.5 ns = 1.85x)
- `ZDOTV n=1024`: 1734.7 -> 375.2 ns (4.62x median; min 413.6 -> 189.7 ns = 2.18x)
- `ZDOTV n=16384`: 18660.1 -> 15737.9 ns (1.19x median; min 6716.6 -> 4180.4 ns = 1.61x)
