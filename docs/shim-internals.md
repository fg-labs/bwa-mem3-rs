# Shim internals

How `bwa-mem3-sys`'s C/C++ shim depends on the vendored bwa-mem3 source, and what has to stay true for its output to match `bwa-mem3 mem` byte for byte. Most of these are contracts the compiler cannot check. The last section collects what to diff on every vendor refresh.

## Pairing depends on `MATE_SORT=0`

The shim delegates the paired-end decision to upstream's `mem_pair_resolve_batch_post` (fg-labs/bwa-mem3#515) and then runs its own BAM emission. That function branches on `#if MATE_SORT`; only the `MATE_SORT=0` path is exercised and audited by the shim. If upstream flips the default, pairing would move to an untested branch. `build.rs` asserts `-DMATE_SORT=0` in the vendored Makefile.

## `mem_opt_t` / `mem_pestat_t` layouts are mirrored

They live in `shim/bwa_shim_types.h` (what bindgen reads) and in upstream's `bwamem.h` (what `bwa_shim_align.cpp` includes). Both must stay byte-identical: the shim allocates the real struct via upstream's `mem_opt_init()`, so field-order or size drift silently corrupts the offsets Rust reads and writes through the bindgen view.

`shim/bwa_shim_layout_assert.cpp` guards this. It includes the POD under renamed tags, then the real `bwamem.h`, and `static_assert`s `offsetof`/`sizeof` field by field, so drift fails `cargo build`. bindgen's own `bindgen_test_layout_mem_opt_t` only checks Rust against the POD copy, not the POD against upstream. The same TU checks the `MEM_F_*` flag values the POD hardcodes, since bindgen's `allowlist_var("MEM_F_.*")` reads only the POD.

When `bwamem.h`'s `} mem_opt_t;` or `} mem_pestat_t;` struct changes on a refresh, update `shim/bwa_shim_types.h` and the field list in `bwa_shim_layout_assert.cpp` together.

## C++ linkage

Some `bwamem.h` symbols (internal helpers, `mem_opt_init`) are not `extern "C"`. A forward declaration in the shim for such a symbol must sit outside `extern "C"` so the mangled name matches; conversely, symbols `bwa.h` declares inside `extern "C"` (e.g. `bwa_fill_scmat`) need C linkage.

## Encodings the emitter remaps

- CIGAR: bwa-mem3's `mem_aln_t.cigar` uses the table `MIDSH` (M=0 I=1 D=2 S=3 H=4); BAM uses `MIDNSHP=X` (N=3, S=4, H=5). `bwa_cigar_to_bam` in `bwa_shim_align.cpp` remaps before writing; never copy bwa-mem3 opcodes verbatim.
- SEQ: `mem_kernel1_core` rewrites each read's `seq` in place via `nst_nt4_table` to 2-bit codes (0=A 1=C 2=G 3=T 4=N). The emitter maps them to BAM nibbles with `bwa2_to_bam4`, and `bwa2_complement` for the reverse strand.

## Vendored TUs left out of the build

`build.rs` skips `main.cpp`, the index builders (`bwtindex.cpp`, `fm_index_writer.cpp`, `index_prelude.cpp`, `libsais_build.cpp`), the htslib writers (`bam_writer.cpp`, `meth_bam.cpp`) and `fastmap.cpp`. It globs only `src/*.cpp`, so the C FASTQ reader (`fast_reader.c`, `fast_reader_bseq.c`, `fr_fastq.c`) is never compiled. `scripts/vendor-drop-subtrees.txt`, read by both `refresh-bwa-mem3.sh` and `bwa-mem3-drift-report.sh`, prunes `ext/htslib`, `ext/libsais`, `ext/mimalloc`, `ext/doctest`, `ext/zlib-ng` and upstream's `test/`; restore a submodule (or edit the list) before re-enabling anything that needs it.

`alt_lift.cpp` includes `htslib/sam.h` but is compiled, because `mem_kernel2_core` and the pairing code call into it. It uses only the BAM CIGAR encoding, which `shim/compat/htslib/sam.h` supplies (on the baseline include path). That header defines only what `alt_lift.cpp` uses, so a new htslib use there fails the build on the missing name. Delete it once upstream stops including htslib.

`fastmap.cpp` is excluded because it pulls in the fast FASTQ reader, `numa` and htslib. The shim instead carries file-local copies of `worker_alloc` / `worker_free` in `shim/bwa_shim_align.cpp`. The allocation set must match what `mem_kernel1_core` / `mem_kernel2_core` expect: a per-thread buffer upstream adds and the copy misses is an uninitialized pointer the kernels grow from (examples: the `mem_cache` rescue buffers, `rescue_skip_set`, `worker_t::emit_prefix`, `smem_sort_scratch[].pairs`, `worker_t::alt_oa`). The copies are not verbatim: upstream sizes `chain_scratch` / `seed_scratch` as `nthreads * BATCH_SIZE` indexed by `tid`, while the shim's worker is always `nthreads = 1` and `seed_extend_reads` fuses seeding and extension per `BATCH_SIZE` chunk, so both arrays are one chunk-local `BATCH_SIZE` window indexed `[0, nseq)`. Do not take the compiler's `auxSeedBuf` did-you-mean for the old field names; nothing allocates it.

## Per-tier kernel build and link order (x86_64)

Four SIMD-bearing TUs (`bandedSWA.cpp`, `kswv.cpp`, `ksw.cpp`, `sam_encode.cpp`) are compiled once per tier (`sse41`, `sse42`, `avx`, `avx2`, `avx512bw`) with `-DKERNEL_VARIANT=_<tier>`; `kernel_dispatch.h` mangles exported symbols per tier and `simd_dispatch.cpp` picks one at runtime. On aarch64 they compile once with `KERNEL_VARIANT` unset.

Link order matters. Inline and template functions in a kernel TU are weak symbols compiled with that tier's `-m` flags, and the linker keeps the first copy it loads. If the avx512bw copy wins, non-AVX-512 CPUs die with SIGILL. `build.rs` compiles the baseline (step 4a) before the tiers (4b, lowest first), each `+whole-archive`, and asserts the order; don't reorder those compiles or `KERNEL_TIERS_X86`. CI's `isa-leak` job runs `scripts/check-isa-leak.sh` on the release binary; run it after any change to the kernel build or link setup.

## Bisulfite (`--meth`) is dual-coordinate

`--meth` needs a dual index from `bwa-mem3 index --meth`: the converted, f/r-doubled seed FM-index (`<ref>.meth.*`) plus the original reference, of which only `.amb`/`.ann`/`.pac` are read (so `--meth-only` indexes load too). `BwaIndex::load_meth` / `load_meth_with_threads` → `shim_align_idx_load_meth_threads` keep the original `bns`/`pac` resident and pac-fetch the original reference on demand.

Seeding runs against the converted index; everything after the seed→original remap in `mem_kernel1_core`/`mem_kernel2_core` (insert size, pairing, `mem_reg2aln`, output rids, header contigs via `shim_header_bns`) is in original coordinates. Per read the shim keeps the unconverted bases in `bseq1_t.meth_orig_seq` and projects `seq` in place (R1 C→T, R2 G→A) before seeding.

- `bseq1_t.meth_base_ot` must be set (R1 = OT = 1, R2 = OB = 0). Zero is the valid encoding for OB, so leaving it unset makes the seed-chemistry filter in `meth_seed_to_orig` silently discard every R1 seed.
- `mem_reg2aln` and `mem_gen_alt` take `meth_orig_seq` so NM/MD/CIGAR and every `XA:Z` sub-entry's NM reflect the original read.
- `compute_record_fields` emits `XR:Z`, `XG:Z` and `XM:Z` (via upstream `meth_build_xm`, with `opt->meth_chem`), and `HN:i` on the same gate as upstream's writers (`p.HN >= 0 && opt->compat->emit_hn`).
- SEQ is the original read, not `s->seq`: forward strand upper-cased (IUPAC kept), reverse complemented through `nst_nt4_table` (non-ACGT becomes N); `serialize_record` does this from `meth_orig_seq`. A raw-`0x100` (`-a`) record carries no SEQ/QUAL, and `bin` follows htslib `bam_set1` (`reg2bin(pos, pos + max(rlen, 1))`).
- All meth code is gated on `opt->meth_mode` / non-NULL `meth_orig_*`.

Option defaults: `main_mem` (`fastmap.cpp`) does more than `mem_opt_apply_meth_defaults`. The shim calls upstream's `meth_opts_finalize` in `main_mem`'s order, then (only under `meth_mode`) the bundle and `band_cert = 0`, so `set_meth(true)` must precede `apply_meth_defaults`. `meth_opts_finalize` can `exit(1)` on an invalid `--meth-context cpg`; a library must not exit, so `shim_opts_meth_context_error` runs those checks first and `MemOpts::apply_meth_defaults` returns `Error::InvalidOpts`. `MemOpts::check_meth_options` repeats the check (plus `main_mem`'s refusal of `b <= 0` under `--meth`) at every alignment entry point, because later setters can undo it. Upstream's "explicit flag wins" mask is `MemOpts::meth_explicit` (`BWA_SHIM_METH_SET_*` in `shim/bwa_shim_meth.h`). SPEC30 seed pruning changes output only on repetitive references, which is why `meth_cli_parity_chem.rs` uses a repeat-family reference and first checks pruning changes the CLI's output there.

Scoring bounds: `MemOpts::check_effective_scoring` mirrors upstream's `check_effective_scoring` and the ranges `main_mem`'s parser (`parse_bounded_i64`) enforces for every knob a setter can write, since setters accept any `i32` and the kernels overflow, divide by zero or write past a band outside them. Both checks run as `MemOpts::validate_for_alignment` via `check_alignment_preconditions`. `MemPeStat` is deliberately not held to the `-I` parser's rules. Matrix refills are skipped while `b` is unstorable (`shim_b_storable`, behind `bwa_shim_opts_fill_scmat` and `bwa_shim_opts_fill_meth_mat`), and every C entry point refuses such options (`shim_opts_alignable`) for raw `mem_opt_t` callers. `band_cert` and `skip_contained_ext` need no mirror: upstream re-checks both inside the kernels.

## Secondary folding into `XA:Z`

The shim emits records from the alnreg list itself instead of calling `mem_reg2sam`, so it reproduces that function's policy. On the single-end and no-pairing paths it calls `mem_gen_alt` to build `XA:Z`, then skips any region upstream's `mem_reg2sam_emits_region` rejects (secondary, below `opt->T`, below `drop_ratio`). The 2nd+ emitted region gets `0x800`, or `0x100` under `MEM_F_NO_MULTI` (`-M`, which `--meth` sets); its MAPQ follows the primary's unless `MEM_F_KEEP_SUPP_MAPQ` is set or the region is ALT, and `supp_rep_hard_cap` can zero it. `MEM_F_ALL` (`-a`) adds non-ALT secondaries as `0x100` records with no `XA:Z`. `lists[k]` stays 1:1 with `a[k]`; a parallel `emit[k]` mask gates the append.

The paired branch of `emit_resolved_pair` is separate. When `mem_pair` selects a non-top region (`z[k] != 0`), `mem_pair_resolve_batch_post` promotes it and reassigns the old SE-primary into its group, leaving that region with `secondary < 0` but `secondary_all >= 0`. Upstream emits only `z[k]` (plus at most one ALT supplementary, `mem_pe_alt_slot`), so the paired branch returns early and never runs the `emit[k]` loop, which keys off `secondary` alone and would surface the old primary. `cli_parity_pair_select.rs` pins this.

## Defaulted parameters are a silent-breakage surface

Several `bwamem.h` functions the shim calls take C++ default arguments, and upstream keeps adding them. A new one compiles clean at every call site and silently selects the legacy path. The same holds for new `bseq1_t` / `mem_opt_t` fields the caller should populate: they come up zero from `calloc`, and zero is often meaningful. Current defaulted parameters:

| function | defaulted param(s) |
|---|---|
| `mem_gen_alt` | `meth_orig_query`, `want0`, `want1`, `emitted_only` |
| `mem_reg2aln` | `meth_orig_query`, `want_md`, `reuse`, `made`, `made_NM` |
| `mem_kernel1_core` / `mem_kernel2_core` | `meth_orig_bns`, `meth_orig_pac`; kernel2 also `alt_oa` |
| `mem_matesw_batch_pre` | `mate_meth_ot`, `known_skip` |
| `mem_matesw_batch_post` | `ms_orig`, `mat`, `mate_meth_ot`, `dedup_state`, `known_skip`, `pushed_rb` |

The shim reaches `mem_matesw_batch_*` only through `mem_sam_pe_batch_pre` / `mem_pair_resolve_batch_post`, but a new default there can still change rescue output. `alt_oa` is the `--alt-project primary` `OA:Z` side array: the shim passes none, and `shim_opts_supported` refuses `alt_lift` and every `alt_project_*` knob, since the writer emits neither `XL:Z` nor `OA:Z`. Exposing `--alt-project` means emitting both tags and allocating that array first.

Where upstream exposes a helper that encapsulates a policy (`mem_proper_pair_extra_flag`, `mem_opt_apply_meth_defaults`, `mem_aln_ref_string`, `mem_reg2sam_emits_region`), call it rather than replicating it; a replicated policy drifts.

## Byte parity and the insert-size cohort

`mem_pestat` runs per batch and feeds mate rescue. Rescued regions are appended to the read's alnreg array, and `mem_gen_alt` emits `XA` sub-entries in array order, so a different insert-size model can change rescue results and reorder `XA:Z` without changing its entries. `bwa-rs`'s default `--batch-size 1024` therefore differs from the CLI on borderline pairs; it is a property of how the caller batched, not of the shim. With one batch matching the CLI's first cohort (`-K` bases × threads), output is byte-identical including the `XA:Z` string. Passing a shared model via `align_batch`'s `pestat_in` (see `estimate_pestat`) is not sufficient for split cohorts: each call resets the read IDs to zero, which can change equal-score tie-breaks. Split cohorts also need the global `BwaIdBases` path described below, together with the shared cohort pestat.

Both binaries are self-deterministic, and `ks_introsort` is input-order-dependent but not random, so an `XA` order difference is not a sort tie: check the batch/cohort split first. `opt->alnreg_sort_fast` (`--fast`) is unrelated and not a parity option; it yields a different surviving set.

## Phase split: pair ids, cohort pestat and option snapshots

Pairing depends on state outside the pair: the insert-size model (once per `-K` cohort) and the read ordinal that seeds the `hash_64` tie-breaks (`(n_processed >> 1) + pos` for pairs, `n_processed + i` for singles). The three-phase API makes both explicit: `bwa_shim_pestat_cohort` over every batch of the cohort, then `bwa_shim_pair_emit` with `BwaIdBases` from the cohort's global read offset. The legacy `align_batch` uses ids from 0, and the `pestat_in` model when one is given, otherwise a per-batch estimate. `three_phase_ffi.rs::first_pair_id_reaches_the_tie_break_hash` and the CLI crate's `three_phase_parity.rs` pin this.

The CLI passes each ordinal through `mem_tie_break_id(opt, name, id)`; the shim does the same at its three id sites (`mem_sam_pe_batch_pre`, `mem_pair_resolve_batch_post`, `single_and_emit`'s `mem_mark_primary_se`). Under name mode the CLI hashes its reader's name with a trailing `/` plus digit dropped, so callers need names in that form for parity. `tie_break_mode` outside 0/1 is refused. `MemOpts` does not expose the knob.

Options and index must not change between phases. `Seeds`, `AlnRegs` and `ResidentCohort` record `BwaIndex::id` and `MemOpts::phase_snapshot` (the raw `mem_opt_t` bytes with result-neutral fields blanked), and every consuming call compares both. Blanked fields are the emission-only knobs (`md_mode`, the `MEM_F_XB` bit, `tie_break_mode`) and the two the shim overrides per call (`MEM_F_PE`, `n_threads`). A field a refresh adds is compared by default; if it is emission-only or shim-overridden, add it to the blanked set. A `ResidentCohort` binds its snapshot tentatively on its first non-empty seed-extend (under the shared range lock, after input checks) and publishes it only on success; empty ranges neither bind nor compare the snapshot. `resolve_memo` and `infer_cohort` check the binding under the exclusive lock.

## Mate rescue

`shim_pair_emit` runs `mem_sam_pe_batch_pre` → `sort_classify` → `mem_sam_pe_batch` → `mem_pair_resolve_batch_post`, the CLI's `worker_sam` path. It is the only rescue path: upstream removed the scalar one and requires AVX2+ on x86 (NEON on arm). `mem_pair_resolve_batch_post` has been upstream since fg-labs/bwa-mem3#515, so `patches/` carries nothing for it. The CLI parity suites and `batched_rescue_spanning_multiple_chunks_*` assert byte identity.

## The read-pair memo

`ResidentCohort::seed_extend_with_reps` does not seed pairs marked as duplicates, so kernel1 never converts their bases to 2-bit; the shim converts them itself (`seed_chunk_reps`, a port of upstream's `worker_bwt_memo`), and `resolve_memo` compares 2-bit bases before copying a representative's regions. Each read is converted exactly once, as upstream's `read_memo_convert_non_reps` does; the shim cannot call that helper because it keeps its own representative mask. Re-seeding already-converted bases is a no-op because kernel1 converts through `nst_nt4_decode(c, 4)`, which passes 2-bit codes 0–3 through and sends every other byte through `nst_nt4_table`, which maps 4 to 4 and `-` to 4 (`pair_memo.rs::fallback_keeps_a_dash_base`). The table alone is not idempotent: it maps bytes 0–3 to 4.

To compare against the CLI, run `bwa-mem3 mem --dedup-reads on --cohort-slices 0`: the default sliced first batch disarms the CLI's memo (`mem_align_cohort_slice`), which would make "on == off" hold vacuously. `BWAMEM3_DEDUP_READS_STATS=1` prints the CLI's duplicate count to compare with `MemoStats::dup_pairs`.

## `compat_target_t` switches

Output shaping lives in a data table (`vendor/bwa-mem3/src/compat_target.h` / `.cpp`); consumers read fields off `opt->compat`, so a switch nobody reads is a silent divergence. `mem_opt_init` always sets `opt->compat` and this crate exposes no `--compat` selector, so the only reachable row is `COMPAT_TARGET_OFF`, which turns everything on (`emit_hd`, `read_sidecar`, `emit_mq`, `emit_hn`, `has_xb`) and leaves the two bwa-mem2 emulation switches at 0.

| field | honored | where |
|---|---|---|
| `emit_hd` / `hd_line` | yes | `BwaIndex::sam_header` (upstream's `bwa_build_sam_hdr`) → `write_bam_header` |
| `emit_mq` | yes | `compute_record_fields` |
| `emit_hn` | yes | `compute_record_fields` |
| `read_sidecar` | no, deliberate | see below |
| `chain_flt_resurrect_empty`, `sa_sentinel_drop_offset` | inherited | read inside upstream's kernels |
| `has_xb` | n/a | read only by the CLI's `--compat` guard; the tag name keys off `MEM_F_XB`, recorded as `BwaAlignedFields::xa_is_xb` and surfaced as `AltHits::Xa` / `AltHits::Xb`. `MemOpts` cannot set `MEM_F_XB`. |
| `md_mode` (not a compat field) | yes | `compute_record_fields` omits MD under `MEM_MD_NONE`; exposed as `MemOpts::set_md_mode` / `bwa-rs mem --md` |

The `@HD` + `@SQ` block always comes from upstream's `bwa_build_sam_hdr` (`bwa_shim_header_text` → `BwaIndex::sam_header`); never spell the header out. `header_parity.rs` pins `@HD`/`@SQ` and `cli_parity_alt.rs` the `AH:*` tags. The sidecar and `@PG` inputs are passed as NULL on purpose.

`read_sidecar` makes the CLI load `<prefix>.hdr` / `<baseprefix>.dict` and merge it into the header (for `ref.fasta` the fallback is `ref.dict`, not `ref.fasta.dict`). It is header provenance and changes no record, and a half-right merge is worse than a minimal header, so it is not implemented. With a sidecar present the headers differ, and if the sidecar's `@SQ` order differs from the index's, the CLI's BAM writer remaps `tid`/`mtid` by name while `bwa-rs` keeps index order.

## Vendor refresh checklist

The drift report from `scripts/bwa-mem3-drift-report.sh` covers what can be detected mechanically (see `CONTRIBUTING.md`). By hand, on every refresh:

- Diff `mem_opt_t` / `mem_pestat_t` in `bwamem.h`; update `shim/bwa_shim_types.h` and `bwa_shim_layout_assert.cpp`.
- Diff the full declaration of every `bwamem.h` function the shim calls for new or changed defaulted parameters (any default, not only `= NULL` / `= -1`), and `bwa.h`'s `bseq1_t` for new fields.
- Diff upstream's `worker_alloc` / `worker_free` in `fastmap.cpp` against the shim's copies.
- Diff `main_mem`'s `meth_mode` block and `meth_opts_finalize` (`meth_opts.cpp`) against `shim_opts_apply_meth_defaults` / `shim_opts_meth_context_error`, and grep `fastmap.cpp` for `parse_bounded_i64` to check each bound against a setter.
- Diff `compat_target.h` for new fields and `compat_target.cpp` for changes to the `off` row.
- Check new `mem_opt_t` fields against the `phase_snapshot` blanked set.
