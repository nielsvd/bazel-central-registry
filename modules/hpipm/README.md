# HPIPM Bazel Module

This directory provides Bazel Central Registry (BCR) packaging for
[HPIPM](https://github.com/giaf/hpipm) (High-Performance Interior Point Method),
depending on `@blasfeo`.

## Overlay Design

- **Source list parity**: Modeled after upstream `Makefile` (which includes
  `sim_core/`, `ocp_qp/{d,s}_ocp_qcqp_red.c`, and `AVX512` support in addition
  to everything in `CMakeLists.txt`).
- **Target selection (`--@hpipm//:target`)**: Defaults to `AUTO`, which derives
  directly from `@blasfeo`'s active effective target:
  - `@blasfeo//:isa_avx512` -> `AVX512`
  - `@blasfeo//:effective_target_x64_intel_haswell`, `sandy_bridge`,
    `amd_bulldozer` -> `AVX`
  - Otherwise (ARM, `X64_INTEL_CORE`, `GENERIC`, Windows/MSVC) -> `GENERIC`

  Explicit overrides (`AVX512`, `AVX`, `GENERIC`) are supported, and `AVX` /
  `AVX512` are guarded via `target_compatible_with` to require `x86_64` and a
  non-MSVC compiler (upstream AVX intrinsics files include `<mmintrin.h>`).
- **`EXT_DEP` alignment**: Automatically inherits `@blasfeo//:ext_dep` via
  `blasfeo_target.h` (and mirrors `EXT_DEP` in `local_defines`) so HPIPM and
  BLASFEO can never drift on `EXT_DEP`.
- **Runtime checks (`--@hpipm//:runtime_checks`)**: `bool_flag`, defaults to
  `True` (matching upstream `CMakeLists.txt`).
- **Generated header**: Generates `include/hpipm_target.h` matching upstream
  `Makefile`, with zero propagated `defines` on `@hpipm`.
- **`overlay/bcr_test/`**: Standalone `bcr_test_module` verifying external C and
  C++ consumption across default and non-default `@blasfeo` configurations.
- **Archive format (`.zip`)**: Uses `0.1.4.zip` rather than `0.1.4.tar.gz`
  because the upstream `0.1.4` tag contains an absolute symlink
  (`experimental/andrea/notes/syscop.bib -> /home/andrea/syscop_bibtex/syscop.bib`)
  rejected by Python 3.12+ PEP 706 `tarfile` extraction in `bcr_validation.py`.
