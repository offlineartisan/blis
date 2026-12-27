# Flow Ledger: `flame/blis`

## Environment
- Host CPU: AMD Ryzen 9 7900X3D 12-Core Processor (x86-64 Linux)
- Baseline HEAD: `1906115` (`upstream/master`)
- Effective license: BSD-3-Clause (permissive; `rattle_opt` publishable)

## Baseline Inspection
- `./configure --disable-threading auto` selects `zen4`.
- `config_registry` shows `haswell`, `skx`, `knl`, `zen`, `zen2`, `zen3`, and `zen4` all share `kernels/zen`.
- None of those configs override `BLIS_DOTV_KER` for `BLIS_SCOMPLEX` or `BLIS_DCOMPLEX`.
- Disassembly of `lib/zen4/libblis.so` confirms `bli_cdotv_zen4_ref` and `bli_zdotv_zen4_ref` use 128-bit `xmm` with per-element `vmovq`/`vinsertps` and `vmovhpd`/`vmovlpd` deinterleaving.

## Verification Log
- Pending baseline `make testblas` completion.
