# Target Sheet: `flame/blis`

- **Repository:** `https://github.com/flame/blis` (base branch: `master`, HEAD: `1906115`)
- **Local checkout:** `/home/offlineartisan/code/rattle-scratchpad/blis`
- **License:** `BSD-3-Clause` (root `LICENSE` and target file headers in `ref_kernels/1/bli_dotv_ref.c`, `kernels/zen/1/bli_dotv_zen_int.c`, `kernels/zen/bli_kernels_zen.h`)
- **AI policy:** Checked `CONTRIBUTING.md` (no AI ban; no CLA/DCO requirement)
- **Open PR overlap:** Checked open PRs (no open PR implements x86-64 AVX2+FMA `cdotv`/`zdotv` kernels in `kernels/zen/1/`)
- **Default shipped build on AMD Ryzen 9 7900X3D:** `./configure --disable-threading auto` (selects `zen4`), `make -j4`. Also verified `haswell` shares `kernels/zen/`.
- **Test gate:** `make testblas -j4` (all BLAS s/d/c/z level 1/2/3 tests)
- **Compiler:** `gcc` with BLIS `zen4` / `haswell` flags (`CKVECFLAGS` for `kernels/zen/`, `CRVECFLAGS` for `ref_kernels/`)
- **Target symbol(s):** `bli_cdotv_zen4_ref` / `bli_zdotv_zen4_ref` (and `bli_cdotv_haswell_ref` / `bli_zdotv_haswell_ref`, `bli_cdotv_zen*_ref` / `bli_zdotv_zen*_ref`) in `ref_kernels/1/bli_dotv_ref.c:37-122`
- **Shipped callers:** `config/{haswell,zen,zen2,zen3,zen4,skx,knl}/bli_cntx_init_*.c` register only `BLIS_FLOAT` and `BLIS_DOUBLE` for `BLIS_DOTV_KER`, leaving `BLIS_SCOMPLEX` and `BLIS_DCOMPLEX` on the reference kernel `bli_dotv_ref.c` -> `bli_cdotv_ex()` / `bli_zdotv_ex()` -> `cdotu_` / `cdotc_` / `zdotu_` / `zdotc_`.
- **Root cause observed in disassembly (`lib/zen4/libblis.so`):** GCC auto-vectorizes `bli_cdotv_zen4_ref` and `bli_zdotv_zen4_ref` to 128-bit `xmm` only, using `vmovq`/`vinsertps` (float) and `vmovupd`/`vmovhpd`/`vmovlpd` (double) to deinterleave AoS complex pairs with unfused `vmulps`/`vaddps` (`vmulpd`/`vaddpd`).
- **Contract regime:**
  - `rattle_opt`: Regime B (0-ULP IEEE-754 FMA lane equivalence reusing `@rattle_dsp_proofs//dsp_core` `cmac_fma_f32x8` / `cmac_fma_f64x4` / `conj_cmul_fma_*` + Regime C exact ℚ multi-accumulator dot equivalence via `dot_4way_eq_seq_q` / `dot8_eq_seq_q`).
  - Native C backport: AVX2+FMA interleaved complex dot product with multi-accumulator unrolling (`kernels/zen/1/bli_dotv_zen_int.c`), verified against BLAS tolerance and reference sequential oracle (summation order changes across SIMD lanes/accumulators).
