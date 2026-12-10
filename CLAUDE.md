# CLAUDE.md

Guidance for working in this repository. `docs/shim-internals.md` holds the detailed shim/vendor contracts summarized below; `CONTRIBUTING.md` covers setup, the vendor-bump workflow and releases.

## Layout

`bwa-mem3-rs` wraps [bwa-mem3](https://github.com/fg-labs/bwa-mem3), emits packed BAM records, and leaves all parallelism to the caller.

- `bwa-mem3-sys`: unsafe FFI, the vendored C/C++ source and our shim.
  - `vendor/bwa-mem3/`: pristine snapshot of `fg-labs/bwa-mem3@main` at `vendor/COMMIT`. Never edit it in place; refresh with `scripts/refresh-bwa-mem3.sh`. Fixes belong upstream on `main`.
  - `patches/`: numbered `.patch` files applied at build time. Empty today, and the goal is to keep it that way.
  - `shim/`: `bwa_shim.h` is the header bindgen consumes. `bwa_shim.cpp` uses our POD copies of `mem_opt_t` / `mem_pestat_t` (`bwa_shim_types.h`); `bwa_shim_align.cpp` includes upstream's real headers and bridges via opaque pointers.
  - `src/bindings.rs`: committed bindgen output, so consumers need no libclang.
- `bwa-mem3-rs`: safe API (`BwaIndex`, `MemOpts`, `MemPeStat`, `Seeds`, `AlignmentBatch`, `Record`, `ResidentCohort`). Phase split `seed_batch` → `extend_batch`; convenience `align_batch`.
- `bwa-mem3-rs-cli`: the `bwa-rs mem` binary.
- `bwa-mem3-py`: PyO3 bindings, built with maturin; excluded from the `ci-build`, `ci-lint` and `ci-test` aliases.
- `bwa-mem3-test-util`: unpublished helpers shared by the test suites.

## Build and test

```bash
cargo ci-build && cargo ci-lint && cargo ci-test   # aliases in .cargo/config.toml; build/lint/test exclude bwa-mem3-py
cargo ci-fmt
BWA_MEM3_RS_TEST_REF=/path/to/index/prefix cargo ci-test   # integration tests skip without it
cargo test -p bwa-mem3-rs-cli --test e2e   # needs bwa-mem3 (or BWA_MEM3_BIN) and samtools
```

## Rules that bite

- After editing `shim/bwa_shim.h`, regenerate and commit bindings: `BWA_MEM3_SYS_WRITE_BINDINGS=1 cargo build -p bwa-mem3-sys --features regenerate-bindings`. CI's `bindings` job fails on drift.
- `bwa-mem3-py/python/bwa_mem3/_bwa_mem3.pyi` is a hand-written stub of `bwa-mem3-py/src/lib.rs`. mypy never imports the extension, so a drifted stub passes silently; update it in the same commit as any `#[pyclass]`, `#[pymethods]`, `#[pyfunction]` or `shm` change.
- `mem_opt_t` / `mem_pestat_t` exist twice (POD copy and upstream `bwamem.h`) and must stay byte-identical; `shim/bwa_shim_layout_assert.cpp` enforces it at build time, so update both together.
- The vendored Makefile must keep `-DMATE_SORT=0`; the shim's pairing relies on that branch and `build.rs` asserts it.
- On x86_64, don't reorder the baseline/kernel-tier compiles in `build.rs` or `KERNEL_TIERS_X86`: link order decides which tier's weak symbols win, and the wrong one SIGILLs on CPUs without AVX-512. Run `scripts/check-isa-leak.sh` on a release binary after touching the kernel build.
- bwa-mem3 CIGAR opcodes (`MIDSH`) and post-kernel1 `seq` (2-bit) are not BAM encodings; the shim remaps both.
- Upstream keeps adding C++ default arguments and zero-initialized struct fields. These compile clean and silently select legacy behaviour, so check every call site on a refresh. Prefer calling an upstream policy helper over replicating it.
- Never hand-write the SAM header; it comes from upstream's `bwa_build_sam_hdr`.
- The library must not `exit()`: upstream option checks that exit are mirrored as `Result` errors in `MemOpts` (`validate_for_alignment`, `check_meth_options`).
- `--meth` works in two coordinate systems and needs `bseq1_t.meth_base_ot` set (zero is a valid value, not "unset").
- Byte parity with `bwa-mem3 mem` holds only when the caller's batch matches the CLI's insert-size cohort; an `XA:Z` order difference means a cohort split, not a sort tie.
- Options and index must not change between phases; `phase_snapshot` and `BwaIndex::id` enforce this. A new `mem_opt_t` field that only affects emission must be added to the snapshot's blanked set.

Each of these is explained in `docs/shim-internals.md`, which also has the by-hand checklist for a vendor refresh.

## Commits

Conventional Commits, signed (`-S`); see `CONTRIBUTING.md`.
