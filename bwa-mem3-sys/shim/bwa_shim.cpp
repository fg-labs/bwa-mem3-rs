/* bwa-mem3-sys/shim/bwa_shim.cpp
 *
 * Shim implementation for the Rust FFI crate.
 *
 * STATUS: index lifecycle + error TLS + verbosity are wired to real
 * bwa-mem3 public API. The alignment entry points (seed_batch,
 * extend_batch, align_batch, estimate_pestat) are stubs that return
 * NULL/non-zero with a "not yet implemented" error. Filling them in
 * requires replicating the init sequence from fastmap.cpp's
 * `memoryAlloc` and `mem_process_seqs` in a reentrant, single-threaded
 * form, and then emitting packed BAM bytes from `mem_aln_t` values
 * directly.
 *
 * See docs/shim-internals.md for the shim's contracts with the vendored source.
 */

#include "bwa_shim.h"

/* Include upstream's real bwamem.h to static-assert our copied mem_opt_t
 * layout still matches. `bwa_shim_types.h` defines mem_opt_t first (via
 * bwa_shim.h), and bwamem.h redefines it — but C++ forbids redefinition of
 * a struct with different body, so we re-namespace upstream's into a nested
 * struct via preprocessor trickery before inclusion.
 *
 * Simpler: extract the field offset checks into a separate TU. For now,
 * rely on build-time review when refreshing vendor/ and document in the
 * types header. (Layout verification is a follow-up task.)
 */
#include <errno.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Forward declarations from vendored bwa-mem3 public headers. We avoid
 * including the full C++ headers here because bwa_shim.cpp is compiled as
 * C++; including "bwa.h" directly pulls in the whole graph. Instead we
 * declare only the symbols we actually call. */

/* bwa-mem3 internals we reference from this TU. All wrapped functions live
 * in bwa_shim_align.cpp which includes upstream's real headers; here we only
 * need the shim_align_* bridge declarations. */
mem_opt_t *mem_opt_init(void);  /* C++ linkage, matches bwamem.h */
void mem_opt_fill_meth_mat(mem_opt_t *opt);  /* C++ linkage, matches bwamem.h */
/* C linkage, unlike its neighbours above: bwa.h declares this one inside an
 * `extern "C"` block (bwa.h:94,106), so the mangled name would not resolve
 * (see "C++ linkage" in docs/shim-internals.md). */
extern "C" void bwa_fill_scmat(int a, int b, int8_t mat[25]);

extern "C" {
    struct ShimReadPair {
        const char    *r1_name;  size_t r1_name_len;
        const uint8_t *r1_seq;   size_t r1_seq_len;
        const uint8_t *r1_qual;
        const char    *r2_name;  size_t r2_name_len;
        const uint8_t *r2_seq;   size_t r2_seq_len;
        const uint8_t *r2_qual;
    };
    struct ShimAlignOutput;

    void *shim_align_idx_load(const char *prefix);
    void *shim_align_idx_load_threads(const char *prefix, int n_threads);
    void *shim_align_idx_load_meth_threads(const char *seed_prefix, const char *orig_prefix,
                                           int n_threads);
    int   shim_align_idx_is_meth(void *fmi);
    void  shim_align_idx_free(void *fmi);
    size_t shim_align_idx_n_contigs(void *fmi);
    const char *shim_align_idx_contig_name(void *fmi, size_t i);
    int64_t shim_align_idx_contig_len(void *fmi, size_t i);
    /* Reads opt->compat, which is an opaque `const void *` in our POD view of
     * mem_opt_t (bwa_shim_types.h) -- only bwa_shim_align.cpp, which includes
     * upstream's real compat_target.h, can dereference it. The POD and the
     * real struct are asserted layout-identical at build time, so passing the
     * POD pointer through is sound. */
    const char *shim_compat_hd_line(const mem_opt_t *opts);
    /* Calls upstream's bwa_build_sam_hdr with opt->compat (opaque here, as
     * above), so it too lives in bwa_shim_align.cpp. */
    char *shim_align_header_text(void *fmi, const mem_opt_t *opts);
    /* Calls upstream's mem_opt_apply_meth_defaults, which has C++ linkage
     * (bwamem.h declares it outside any extern "C" block -- see "C++ linkage" in
     * docs/shim-internals.md), so it can only be reached from
     * bwa_shim_align.cpp where the real header is included. */
    const char *shim_opts_apply_meth_defaults(mem_opt_t *opts, unsigned explicit_mask);
    /* Needs upstream's meth enums, so it lives beside the above. */
    const char *shim_opts_meth_context_error(const mem_opt_t *opts, int resolve_taps_default);

    struct ShimSeeds;
    struct ShimScratch; struct ShimRegs;
    struct ShimSingleRead { const char *name; size_t name_len; const uint8_t *seq; size_t seq_len; const uint8_t *qual; };
    struct ShimReadBatch { const ShimReadPair *pairs; size_t n_pairs; const ShimSingleRead *singles; size_t n_singles; };

    ShimSeeds       *shim_seed_batch(
        void *fmi, const mem_opt_t *opts,
        const ShimReadPair *pairs, size_t n_pairs);
    void             shim_seeds_free(ShimSeeds *seeds);

    ShimAlignOutput *shim_extend_batch(
        void *fmi, const mem_opt_t *opts, ShimSeeds *seeds,
        const mem_pestat_t *pestat_in);

    ShimAlignOutput *shim_align_batch(
        void *fmi, const mem_opt_t *opts,
        const ShimReadPair *pairs, size_t n_pairs,
        const mem_pestat_t *pestat_in);

    int shim_estimate_pestat(
        void *fmi, const mem_opt_t *opts,
        const ShimReadPair *pairs, size_t n_pairs,
        mem_pestat_t *pestat_out);

    /* Three-phase primitives (Task 3). */
    ShimScratch *shim_scratch_new(void);
    void         shim_scratch_free(ShimScratch *sc);
    ShimRegs    *shim_seed_extend(void *fmi, const mem_opt_t *opts, ShimScratch *sc, const ShimReadBatch *batch);
    void         shim_regs_free(ShimRegs *r);
    size_t       shim_regs_n_pairs(const ShimRegs *r);
    size_t       shim_regs_n_singles(const ShimRegs *r);
    size_t       shim_regs_heap_bytes(const ShimRegs *r);

    /* Phase 3: cohort pestat + sink-based pair/emit (Task 4). */
    struct ShimIdBases { uint64_t first_single_id; uint64_t first_pair_id; };
    typedef void (*ShimRecordSinkFn)(void *ctx, uint32_t origin_kind, size_t origin_idx,
                                     const uint8_t *body, size_t body_len);
    int shim_pestat_cohort(void *fmi, const mem_opt_t *opts, const ShimRegs *const *regs,
                           size_t n_regs, mem_pestat_t *out);
    int shim_pair_emit(void *fmi, const mem_opt_t *opts, ShimScratch *sc, ShimRegs *regs,
                       const mem_pestat_t *pestat, ShimIdBases ids, ShimRecordSinkFn sink, void *ctx);

    /* Resident-cohort three-phase primitives. */
    struct ShimResidentCohort; struct ShimResidentSegment;
    ShimResidentCohort *shim_resident_cohort_new(int meth_mode);
    void   shim_resident_cohort_free(ShimResidentCohort *c);
    size_t shim_resident_read_overhead(void);
    size_t shim_kernel_batch_size(void);
    int    shim_scratch_tid(const ShimScratch *sc);
    int    shim_resident_segment_holds_reads(const ShimResidentSegment *sg);
    ShimResidentSegment *shim_resident_reserve_pairs(ShimResidentCohort *c, size_t n_reads,
                                                     size_t *first_out);
    ShimResidentSegment *shim_resident_reserve_singles(ShimResidentCohort *c, size_t n_reads,
                                                       size_t *first_out);
    int    shim_resident_write_pair(ShimResidentSegment *sg, size_t i, const ShimReadPair *pair,
                                    size_t *added);
    int    shim_resident_write_single(ShimResidentSegment *sg, size_t i,
                                      const ShimSingleRead *single, size_t *added);
    int    shim_resident_write_pairs(ShimResidentSegment *sg, const ShimReadPair *pairs,
                                     size_t n, size_t *added);
    int    shim_resident_write_singles(ShimResidentSegment *sg, const ShimSingleRead *reads,
                                       size_t n, size_t *added);
    int    shim_resident_seed_extend(void *fmi, const mem_opt_t *opts, ShimScratch *sc,
                                     ShimResidentSegment *sg);
    int    shim_resident_seed_extend_reps(void *fmi, const mem_opt_t *opts, ShimScratch *sc,
                                          ShimResidentSegment *sg, const int64_t *reps,
                                          size_t n_pairs);
    struct ShimMemoStats { uint64_t dup_pairs, copied, fallback_aligned; };
    int    shim_resident_resolve_memo(void *fmi, const mem_opt_t *opts, ShimScratch *sc,
                                      ShimResidentCohort *c, ShimMemoStats *out);
    int    shim_resident_pestat_cohort(void *fmi, const mem_opt_t *opts,
                                       const ShimResidentCohort *c, mem_pestat_t *out);
    int    shim_resident_pair_emit(void *fmi, const mem_opt_t *opts, ShimScratch *sc,
                                   ShimResidentSegment *sg, const mem_pestat_t *pestat,
                                   ShimIdBases ids, size_t origin_base,
                                   ShimRecordSinkFn sink, void *ctx);
    /* Structured-fields variant; BwaFieldSinkFn comes from bwa_shim_fields.h,
     * which bwa_shim_align.cpp includes too, so there is no mirrored layout. */
    int    shim_resident_pair_emit_fields(void *fmi, const mem_opt_t *opts, ShimScratch *sc,
                                          ShimResidentSegment *sg, const mem_pestat_t *pestat,
                                          ShimIdBases ids, size_t origin_base,
                                          BwaFieldSinkFn sink, void *ctx);

    size_t         shim_align_out_n_recs(ShimAlignOutput *out);
    size_t         shim_align_out_pair_idx(ShimAlignOutput *out, size_t i);
    const uint8_t *shim_align_out_rec_ptr(ShimAlignOutput *out, size_t i);
    size_t         shim_align_out_rec_len(ShimAlignOutput *out, size_t i);
    void           shim_align_out_free(ShimAlignOutput *out);
    void           shim_align_get_pestat(ShimAlignOutput *out, mem_pestat_t *dst);
}

/* From bwa-mem3's bntseq.h, exposed via bwaidx_t */
struct bntann1_t { int64_t offset; int32_t len; int32_t n_ambs; uint32_t gi;
                   int32_t is_alt; char *name; char *anno; };
struct bntseq_t { int64_t l_pac; int32_t n_seqs; uint32_t seed;
                  struct bntann1_t *anns; /* ... */ };

struct bwaidx_s { struct bntseq_t *bns; /* ... */ };

/* Global verbosity knob in bwa-mem3 */
extern "C" int bwa_verbose;
/* 256-byte buffer; bwa-mem3 reads `bwa_rg_id[0]` truthiness before emitting RG:Z. */
extern "C" char bwa_rg_id[256];

/* -------- thread-local last-error --------------------------------- */

#if defined(_MSC_VER)
#  define BWA_SHIM_TLS __declspec(thread)
#else
#  define BWA_SHIM_TLS __thread
#endif

static BWA_SHIM_TLS char g_last_err[512];

static void shim_set_err(const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(g_last_err, sizeof(g_last_err), fmt, ap);
    va_end(ap);
}
static void shim_clear_err(void) { g_last_err[0] = '\0'; }

extern "C" const char *bwa_shim_last_error(void) {
    return g_last_err[0] ? g_last_err : NULL;
}

/* -------- verbosity ----------------------------------------------- */

extern "C" void bwa_shim_set_verbosity(int level) { bwa_verbose = level; }

#ifndef PACKAGE_VERSION
#  error "build.rs must define PACKAGE_VERSION"
#endif
#ifndef BWA_SHIM_COMPILER_LINE
#  define BWA_SHIM_COMPILER_LINE "unknown"
#endif
extern "C" const char *bwa_shim_version(void) { return PACKAGE_VERSION; }
extern "C" const char *bwa_shim_build_info(void) {
    return "bwa-mem3 " PACKAGE_VERSION "; compiler: " BWA_SHIM_COMPILER_LINE;
}

extern "C" void bwa_shim_set_rg_id(const char *id) {
    if (!id) { bwa_rg_id[0] = '\0'; return; }
    size_t n = strnlen(id, sizeof(bwa_rg_id) - 1);
    memcpy(bwa_rg_id, id, n);
    bwa_rg_id[n] = '\0';
}

/* -------- shared memory ------------------------------------------- */
/* Forward-declare upstream's bwa_shm_* entry points so we don't have to
 * pull bwa_shm.h into this TU. They're plain C linkage in upstream.
 *
 * bwa_shm_stage's second parameter (bns_only) has a default in bwa_shm.h,
 * but a forward declaration here doesn't see it — and C linkage means the
 * linker won't catch an arity mismatch. Declaring it with one argument and
 * calling it with one would leave bns_only sourced from an uninitialized
 * register (garbage on x86-64 SysV, where it rides in esi); a non-zero
 * value stages BNS-only, producing an FMI-less segment that crashes on
 * attach. Mirror the real two-argument signature and pass false (full
 * stage) explicitly. */
extern "C" int bwa_shm_test(const char *prefix);
extern "C" int bwa_shm_stage(const char *prefix, bool bns_only);
extern "C" int bwa_shm_destroy(void);
extern "C" int bwa_shm_list(void);

extern "C" int bwa_shim_shm_test(const char *prefix) {
    shim_clear_err();
    if (!prefix) {
        shim_set_err("null prefix");
        return -1;
    }
    int rc = bwa_shm_test(prefix);
    if (rc < 0) shim_set_err("bwa_shm_test failed (registry inaccessible?)");
    return rc;
}

extern "C" int bwa_shim_shm_stage(const char *prefix) {
    shim_clear_err();
    if (!prefix) {
        shim_set_err("null prefix");
        return -1;
    }
    int rc = bwa_shm_stage(prefix, /*bns_only=*/false);
    if (rc < 0) shim_set_err("bwa_shm_stage failed for '%s'", prefix);
    return rc;
}

extern "C" int bwa_shim_shm_destroy(void) {
    shim_clear_err();
    int rc = bwa_shm_destroy();
    if (rc < 0) shim_set_err("bwa_shm_destroy failed");
    return rc;
}

extern "C" int bwa_shim_shm_list(void) {
    shim_clear_err();
    int rc = bwa_shm_list();
    if (rc < 0) shim_set_err("bwa_shm_list failed");
    return rc;
}

/* -------- options + pestat lifecycle ------------------------------ */
/*
 * mem_opt_t and mem_pestat_t are kept opaque to Rust for now. The shim
 * constructs them via `mem_opt_init` (bwa-mem3 public API) and frees them.
 * A future revision will add a second bindgen pass on bwamem.h to expose
 * the full struct so Rust can mutate fields directly.
 */

extern "C" mem_opt_t *bwa_shim_opts_new(void) {
    shim_clear_err();
    mem_opt_t *o = mem_opt_init();
    if (!o) shim_set_err("mem_opt_init returned NULL");
    return o;
}

extern "C" void bwa_shim_opts_free(mem_opt_t *opts) {
    if (opts) free(opts);
}

extern "C" const char *bwa_shim_compat_hd_line(const mem_opt_t *opts) {
    return shim_compat_hd_line(opts);
}

/* Whether `b` can be stored in the scoring matrices: bwa_fill_scmat negates it
 * as an int (overflow at INT_MIN) and stores int8_t cells. Every refill is
 * skipped while it cannot, leaving every matrix (mat, mat_ot/mat_ob and the
 * cpg 7x7 pair) as it was; such options are refused at every alignment entry
 * point anyway (shim_opts_alignable), and the next storable b rebuilds them.
 * The one copy of this rule (MemOpts::refill_matrices reaches it through
 * bwa_shim_opts_fill_scmat). */
static bool shim_b_storable(const mem_opt_t *opts) {
    return opts->b >= 0 && opts->b <= 128;
}

/* Options this shim cannot align with as the CLI would, refused by every C
 * entry point (through shim_opts_alignable) for raw mem_opt_t callers; MemOpts
 * sets none of these fields, and mem_opt_init leaves them all at their
 * accepted defaults.
 *
 * --alt-project (v0.18.0): the projection itself runs inside upstream's
 * kernels, but the shim's record writer emits neither the lift-source XL:Z tag
 * nor a demoted read's OA:Z, and under alt_project_primary mem_kernel2_core
 * asserts the OA:Z side array, which worker_alloc leaves NULL. Refused rather
 * than handing back records that differ from the CLI's.
 *
 * --tie-break (v0.18.0): the CLI's parser accepts only index (0) and name
 * (1). mem_tie_break_id treats any other value as index, so an out-of-range
 * value would silently mean index here. */
static bool shim_opts_supported(const mem_opt_t *opts, const char *what) {
    const char *alt = opts->alt_lift ? "alt_lift"
                    : opts->alt_project_min_gap ? "alt_project_min_gap"
                    : opts->alt_project_pair_gap ? "alt_project_pair_gap"
                    : opts->alt_project_primary ? "alt_project_primary"
                    : NULL;
    if (alt != NULL) {
        shim_set_err("%s: --alt-project is not supported (opts->%s is set; clear alt_lift "
                     "and every alt_project_* field)", what, alt);
        return false;
    }
    if (opts->tie_break_mode != 0 && opts->tie_break_mode != 1) {
        shim_set_err("%s: opts->tie_break_mode is %d, not 0 (index) or 1 (name)",
                     what, opts->tie_break_mode);
        return false;
    }
    return true;
}

/* The gate every C alignment entry point runs on its options first: an
 * unstorable b, then anything shim_opts_supported refuses. MemOpts runs its own
 * full check (MemOpts::validate_for_alignment) before any of them, but a raw
 * mem_opt_t caller does not. An unstorable b would otherwise align with
 * matrices that still hold the last storable penalty while opt->b, which the
 * MAPQ model and primary marking read, holds the new one. */
static bool shim_opts_alignable(const mem_opt_t *opts, const char *what) {
    if (!shim_b_storable(opts)) {
        shim_set_err("%s: the effective mismatch penalty is %d, outside 0..128; the scoring "
                     "matrices cannot hold it (set a storable opts->b, then "
                     "bwa_shim_opts_fill_scmat)", what, opts->b);
        return false;
    }
    return shim_opts_supported(opts, what);
}

extern "C" int bwa_shim_opts_apply_meth_defaults_masked(mem_opt_t *opts, unsigned explicit_mask) {
    shim_clear_err();
    if (opts == NULL) {
        shim_set_err("null opts");
        return -1;
    }
    /* The bundle multiplies the match score by up to 100 (pen_unpaired), which
     * overflows int -- undefined behaviour -- for an `a` the setters accept but
     * main_mem's parser never would. Refuse it with that parser's range, and
     * MemOpts::check_effective_scoring's message (a unit test pins the two
     * equal), before anything is written. Only the bundle multiplies, so only
     * meth_mode needs it. */
    if (opts->meth_mode && (opts->a < 1 || opts->a > 127)) {
        shim_set_err("-A match score must be an integer in 1..127 (got %d): a score of 0 or less "
                     "leaves nothing to align, and the alignment kernels store it in 8 bits "
                     "(MemOpts::set_match_score)",
                     opts->a);
        return -1;
    }
    const char *err = shim_opts_apply_meth_defaults(opts, explicit_mask);
    if (err) {
        shim_set_err("%s", err);
        return -1;
    }
    bwa_shim_opts_fill_scmat(opts);
    return 0;
}

extern "C" int bwa_shim_opts_apply_meth_defaults(mem_opt_t *opts) {
    return bwa_shim_opts_apply_meth_defaults_masked(opts, 0u);
}

extern "C" const char *bwa_shim_opts_meth_context_error(const mem_opt_t *opts) {
    return opts ? shim_opts_meth_context_error(opts, 0) : "null opts";
}

/* D3 (--meth): (re)build the per-hypothesis bisulfite scoring matrices
 * (mat_ot / mat_ob) from `mat` per opt->meth_scoring. mem_opt_init already
 * calls this once; Rust must call it again after changing meth_scoring so the
 * meth matrices stay consistent (see MemOpts::set_meth / set_meth_scoring).
 * Skipped while b is unstorable, like every other refill: `mat` is then stale,
 * and the next storable b rebuilds both through bwa_shim_opts_fill_scmat. */
extern "C" void bwa_shim_opts_fill_meth_mat(mem_opt_t *opts) {
    if (opts && shim_b_storable(opts)) mem_opt_fill_meth_mat(opts);
}

extern "C" void bwa_shim_opts_fill_scmat(mem_opt_t *opts) {
    if (!opts) return;
    /* An unstorable b keeps the previous matrices (shim_b_storable). Otherwise
     * the meth matrices are refilled with mat, mirroring main_mem
     * (fastmap.cpp:2726, :2730): they are copies of opts->mat, so a stale pair
     * would silently ignore the new scores the moment --meth is enabled.
     * Harmless outside --meth, where mat_ot / mat_ob are never read. */
    if (shim_b_storable(opts)) {
        bwa_fill_scmat(opts->a, opts->b, opts->mat);
        mem_opt_fill_meth_mat(opts);
    }
}

extern "C" int bwa_shim_opts_set_int(mem_opt_t *opts, const char *key, int value) {
    (void)opts; (void)key; (void)value;
    shim_set_err("bwa_shim_opts_set_int: deprecated; set fields directly via Rust");
    return -1;
}

extern "C" mem_pestat_t *bwa_shim_pestat_zero(void) {
    shim_clear_err();
    /* 4-orientation insert-size model. */
    mem_pestat_t *p = (mem_pestat_t *)calloc(4, sizeof(mem_pestat_t));
    if (!p) shim_set_err("pestat_zero alloc failed");
    return p;
}

extern "C" void bwa_shim_pestat_free(mem_pestat_t *p) {
    if (p) free(p);
}

/* -------- index --------------------------------------------------- */

struct BwaIndex {
    void *fmi;  /* FMI_search* (upstream class); opaque to this TU */
};

extern "C" BwaIndex *bwa_shim_idx_load(const char *prefix) {
    shim_clear_err();
    if (!prefix) {
        shim_set_err("null prefix");
        return NULL;
    }
    BwaIndex *h = (BwaIndex *) calloc(1, sizeof(BwaIndex));
    if (!h) {
        shim_set_err("calloc failed");
        return NULL;
    }
    h->fmi = shim_align_idx_load(prefix);
    if (!h->fmi) {
        shim_set_err("FMI_search load failed for '%s'", prefix);
        free(h);
        return NULL;
    }
    return h;
}

/* As bwa_shim_idx_load, loading the FM-index with `n_threads` (>= 1)
 * threads — the CLI's `-t` behavior for index load (fastmap.cpp:2868).
 * `n_threads < 1` is clamped to 1. */
extern "C" BwaIndex *bwa_shim_idx_load_threads(const char *prefix, int n_threads) {
    shim_clear_err();
    if (!prefix) {
        shim_set_err("null prefix");
        return NULL;
    }
    BwaIndex *h = (BwaIndex *) calloc(1, sizeof(BwaIndex));
    if (!h) {
        shim_set_err("calloc failed");
        return NULL;
    }
    h->fmi = shim_align_idx_load_threads(prefix, n_threads);
    if (!h->fmi) {
        shim_set_err("FMI_search load failed for '%s'", prefix);
        free(h);
        return NULL;
    }
    return h;
}

/* D3 (--meth): load a dual index. `seed_prefix` is the converted seed index
 * (`<ref>.meth`), `orig_prefix` the un-converted original reference (`<ref>`).
 * Used with a mem_opt_t whose meth_mode is set. */
extern "C" BwaIndex *bwa_shim_idx_load_meth(const char *seed_prefix,
                                            const char *orig_prefix) {
    return bwa_shim_idx_load_meth_threads(seed_prefix, orig_prefix, /*n_threads=*/1);
}

/* As bwa_shim_idx_load_meth, loading the seed FM-index with `n_threads` (>= 1)
 * threads, as the CLI loads it with `-t`. `n_threads < 1` is clamped to 1. */
extern "C" BwaIndex *bwa_shim_idx_load_meth_threads(const char *seed_prefix,
                                                    const char *orig_prefix,
                                                    int n_threads) {
    shim_clear_err();
    if (!seed_prefix || !orig_prefix) {
        shim_set_err("null prefix");
        return NULL;
    }
    BwaIndex *h = (BwaIndex *) calloc(1, sizeof(BwaIndex));
    if (!h) {
        shim_set_err("calloc failed");
        return NULL;
    }
    h->fmi = shim_align_idx_load_meth_threads(seed_prefix, orig_prefix, n_threads);
    if (!h->fmi) {
        shim_set_err("meth dual-index load failed for seed '%s' / orig '%s'",
                     seed_prefix, orig_prefix);
        free(h);
        return NULL;
    }
    return h;
}

extern "C" void bwa_shim_idx_free(BwaIndex *h) {
    if (!h) return;
    if (h->fmi) {
        shim_align_idx_free(h->fmi);
        h->fmi = NULL;
    }
    free(h);
}

extern "C" size_t bwa_shim_idx_n_contigs(const BwaIndex *h) {
    return h ? shim_align_idx_n_contigs(h->fmi) : 0;
}

/* Non-zero iff `h` was loaded via bwa_shim_idx_load_meth (a --meth dual index).
 * Callers reject a meth_mode/index mismatch before aligning. */
extern "C" int bwa_shim_idx_is_meth(const BwaIndex *h) {
    return (h && h->fmi) ? shim_align_idx_is_meth(h->fmi) : 0;
}

extern "C" const char *bwa_shim_idx_contig_name(const BwaIndex *h, size_t i) {
    return shim_align_idx_contig_name(h->fmi, i);
}

extern "C" int64_t bwa_shim_idx_contig_len(const BwaIndex *h, size_t i) {
    return shim_align_idx_contig_len(h->fmi, i);
}

extern "C" char *bwa_shim_header_text(const BwaIndex *h, const mem_opt_t *opts) {
    shim_clear_err();
    if (!h || !h->fmi || !opts) {
        shim_set_err("null arg");
        return NULL;
    }
    char *text = shim_align_header_text(h->fmi, opts);
    if (!text) shim_set_err("out of memory building the SAM header");
    return text;
}

extern "C" void bwa_shim_header_text_free(char *text) {
    free(text);
}

/* -------- seeds / batches ----------------------------------------- */

/* BwaBatch wraps the ShimAlignOutput produced by shim_align_batch.
 * The records stored inside are packed BAM records. */
struct BwaBatch {
    struct ShimAlignOutput *inner;
};

/* BwaSeeds wraps the ShimSeeds from the align bridge. */
struct BwaSeeds {
    struct ShimSeeds *inner;
};

extern "C" BwaSeeds *bwa_shim_seed_batch(
    const BwaIndex *idx, const mem_opt_t *opts,
    const BwaReadPair *pairs, size_t n_pairs)
{
    shim_clear_err();
    if (!idx || !opts || (n_pairs > 0 && !pairs)) {
        shim_set_err("null arg");
        return NULL;
    }
    if (!shim_opts_alignable(opts, "seed_batch")) return NULL;
    ShimSeeds *inner = shim_seed_batch(
        idx->fmi, opts,
        reinterpret_cast<const ShimReadPair *>(pairs), n_pairs);
    if (!inner) {
        if (!bwa_shim_last_error()) shim_set_err("seed_batch failed");
        return NULL;
    }
    BwaSeeds *s = (BwaSeeds *) calloc(1, sizeof(BwaSeeds));
    s->inner = inner;
    return s;
}

extern "C" void bwa_shim_seeds_free(BwaSeeds *seeds) {
    if (!seeds) return;
    if (seeds->inner) shim_seeds_free(seeds->inner);
    free(seeds);
}

extern "C" BwaBatch *bwa_shim_extend_batch(
    const BwaIndex *idx, const mem_opt_t *opts,
    BwaSeeds *seeds,
    const BwaReadPair *pairs, size_t n_pairs,
    const mem_pestat_t *pestat_in,
    mem_pestat_t *pestat_out)
{
    shim_clear_err();
    (void)pairs; (void)n_pairs;
    if (!idx || !opts || !seeds || !pestat_out) {
        if (seeds) bwa_shim_seeds_free(seeds);
        shim_set_err("null arg");
        return NULL;
    }
    if (!shim_opts_alignable(opts, "extend_batch")) {
        bwa_shim_seeds_free(seeds);
        return NULL;
    }
    /* Transfer the ShimSeeds ownership into the shim bridge. */
    ShimSeeds *inner_seeds = seeds->inner;
    seeds->inner = nullptr;
    free(seeds);

    ShimAlignOutput *inner = shim_extend_batch(idx->fmi, opts, inner_seeds, pestat_in);
    if (!inner) {
        if (!bwa_shim_last_error()) shim_set_err("extend_batch failed");
        return NULL;
    }
    shim_align_get_pestat(inner, pestat_out);
    BwaBatch *b = (BwaBatch *) calloc(1, sizeof(BwaBatch));
    b->inner = inner;
    return b;
}

extern "C" BwaBatch *bwa_shim_align_batch(
    const BwaIndex *idx, const mem_opt_t *opts,
    const BwaReadPair *pairs, size_t n_pairs,
    const mem_pestat_t *pestat_in,
    mem_pestat_t *pestat_out)
{
    shim_clear_err();
    if (!idx || !opts || (n_pairs > 0 && !pairs) || !pestat_out) {
        shim_set_err("null arg");
        return NULL;
    }
    if (!shim_opts_alignable(opts, "align_batch")) return NULL;
    /* Cast our BwaReadPair (from bwa_shim.h) to the bridge's ShimReadPair.
     * Both have identical layout (same fields in same order). */
    ShimAlignOutput *inner = shim_align_batch(
        idx->fmi, opts,
        reinterpret_cast<const ShimReadPair *>(pairs), n_pairs,
        pestat_in);
    if (!inner) {
        if (!bwa_shim_last_error()) shim_set_err("align_batch failed");
        return NULL;
    }
    shim_align_get_pestat(inner, pestat_out);
    BwaBatch *b = (BwaBatch *) calloc(1, sizeof(BwaBatch));
    b->inner = inner;
    return b;
}

extern "C" int bwa_shim_estimate_pestat(
    const BwaIndex *idx, const mem_opt_t *opts,
    const BwaReadPair *pairs, size_t n_pairs,
    mem_pestat_t *pestat_out)
{
    shim_clear_err();
    if (!idx || !opts || !pestat_out) {
        shim_set_err("null arg");
        return -1;
    }
    if (!shim_opts_alignable(opts, "estimate_pestat")) return -1;
    return shim_estimate_pestat(
        idx->fmi, opts,
        reinterpret_cast<const ShimReadPair *>(pairs), n_pairs, pestat_out);
}

/* -------- three-phase API (Task 3) -------------------------------- */

struct BwaScratch { struct ShimScratch *inner; };
struct BwaRegs    { struct ShimRegs *inner; };

extern "C" BwaScratch *bwa_shim_scratch_new(void) {
    shim_clear_err();
    ShimScratch *inner = shim_scratch_new();
    if (!inner) { shim_set_err("scratch alloc failed"); return NULL; }
    BwaScratch *s = (BwaScratch *) calloc(1, sizeof(BwaScratch));
    if (!s) {
        shim_scratch_free(inner);
        shim_set_err("calloc failed");
        return NULL;
    }
    s->inner = inner;
    return s;
}
extern "C" void bwa_shim_scratch_free(BwaScratch *sc) {
    if (!sc) return;
    shim_scratch_free(sc->inner);
    free(sc);
}
extern "C" BwaRegs *bwa_shim_seed_extend(const BwaIndex *idx, const mem_opt_t *opts,
                                         BwaScratch *sc, const BwaReadBatch *batch) {
    shim_clear_err();
    if (!idx || !opts || !sc || !batch) { shim_set_err("null arg"); return NULL; }
    if (batch->n_pairs > 0 && !batch->pairs) { shim_set_err("null pairs"); return NULL; }
    if (batch->n_singles > 0 && !batch->singles) { shim_set_err("null singles"); return NULL; }
    if (!shim_opts_alignable(opts, "seed_extend")) return NULL;
    ShimRegs *inner = shim_seed_extend(idx->fmi, opts, sc->inner,
                                       reinterpret_cast<const ShimReadBatch *>(batch));
    if (!inner) {
        if (!bwa_shim_last_error()) shim_set_err("seed_extend failed");
        return NULL;
    }
    BwaRegs *r = (BwaRegs *) calloc(1, sizeof(BwaRegs));
    if (!r) {
        shim_regs_free(inner);
        shim_set_err("calloc failed");
        return NULL;
    }
    r->inner = inner;
    return r;
}
extern "C" void   bwa_shim_regs_free(BwaRegs *r) { if (!r) return; shim_regs_free(r->inner); free(r); }
extern "C" size_t bwa_shim_regs_n_pairs(const BwaRegs *r)    { return r ? shim_regs_n_pairs(r->inner) : 0; }
extern "C" size_t bwa_shim_regs_n_singles(const BwaRegs *r)  { return r ? shim_regs_n_singles(r->inner) : 0; }
extern "C" size_t bwa_shim_regs_heap_bytes(const BwaRegs *r) { return r ? shim_regs_heap_bytes(r->inner) : 0; }
extern "C" int bwa_shim_pestat_cohort(const BwaIndex *idx, const mem_opt_t *opts,
                                      const BwaRegs *const *regs, size_t n_regs, mem_pestat_t *out) {
    shim_clear_err();
    if (!idx || !opts || !out || (n_regs > 0 && !regs)) { shim_set_err("null arg"); return -1; }
    if (!shim_opts_alignable(opts, "pestat_cohort")) return -1;
    /* Unwrap the handles into a bridge array. */
    const ShimRegs **inner = (const ShimRegs **) malloc((n_regs ? n_regs : 1) * sizeof(*inner));
    if (!inner) { shim_set_err("malloc failed"); return -1; }
    for (size_t k = 0; k < n_regs; ++k) {
        if (!regs[k]) { free(inner); shim_set_err("null regs[%zu]", k); return -1; }
        inner[k] = regs[k]->inner;
    }
    int rc = shim_pestat_cohort(idx->fmi, opts, inner, n_regs, out);
    free(inner);
    if (rc != 0) shim_set_err("pestat_cohort failed");
    return rc;
}

extern "C" int bwa_shim_pair_emit(const BwaIndex *idx, const mem_opt_t *opts, BwaScratch *sc,
                                  BwaRegs *regs, const mem_pestat_t *pestat, BwaIdBases ids,
                                  BwaRecordSinkFn sink, void *ctx) {
    shim_clear_err();
    if (!regs) { shim_set_err("null regs"); return -1; }
    ShimRegs *inner = regs->inner; regs->inner = NULL; free(regs);   /* consumed on every path */
    if (!idx || !opts || !sc || !sink) { shim_regs_free(inner); shim_set_err("null arg"); return -1; }
    if (!shim_opts_alignable(opts, "pair_emit")) { shim_regs_free(inner); return -1; }
    ShimIdBases sids = { ids.first_single_id, ids.first_pair_id };
    int rc = shim_pair_emit(idx->fmi, opts, sc->inner, inner, pestat, sids,
                            reinterpret_cast<ShimRecordSinkFn>(sink), ctx);
    if (rc == -2) { shim_set_err("pair_emit: a batch with pairs requires a cohort pestat (pass bwa_shim_pestat_cohort's output)"); return -1; }
    if (rc != 0)  { shim_set_err("pair_emit failed"); return -1; }
    return 0;
}

/* ---- resident-cohort three-phase API ---------------------------- */

struct BwaResidentCohort { struct ShimResidentCohort *inner; };
/* BwaResidentSegment is never defined: a BwaResidentSegment* IS the shim's
 * ShimResidentSegment*, cast at this boundary. */
static ShimResidentSegment *shim_seg(BwaResidentSegment *sg) {
    return reinterpret_cast<ShimResidentSegment *>(sg);
}

extern "C" BwaResidentCohort *bwa_shim_resident_cohort_new(int meth_mode) {
    shim_clear_err();
    ShimResidentCohort *inner = shim_resident_cohort_new(meth_mode);
    if (!inner) { shim_set_err("resident_cohort_new failed"); return NULL; }
    BwaResidentCohort *c = (BwaResidentCohort *) calloc(1, sizeof(BwaResidentCohort));
    if (!c) { shim_resident_cohort_free(inner); shim_set_err("calloc failed"); return NULL; }
    c->inner = inner;
    return c;
}
extern "C" void bwa_shim_resident_cohort_free(BwaResidentCohort *c) {
    if (!c) return;
    shim_resident_cohort_free(c->inner);
    free(c);
}
extern "C" size_t bwa_shim_resident_read_overhead(void) {
    return shim_resident_read_overhead();
}
extern "C" size_t bwa_shim_kernel_batch_size(void) {
    return shim_kernel_batch_size();
}
extern "C" int bwa_shim_scratch_tid(const BwaScratch *sc) {
    return sc ? shim_scratch_tid(sc->inner) : -1;
}
extern "C" int bwa_shim_resident_segment_holds_reads(const BwaResidentSegment *sg) {
    return shim_resident_segment_holds_reads(shim_seg(const_cast<BwaResidentSegment *>(sg)));
}

/* Map a shim status to the public contract, recording why it failed. The -3
 * message is complete on its own: the Rust wrapper surfaces it verbatim. */
static int resident_status(int rc, const char *what) {
    if (rc == 0) return 0;
    if (rc == -2) { shim_set_err("%s: pairs require a cohort pestat", what); return -2; }
    if (rc == -3) { shim_set_err("%s: resident range lifecycle violated", what); return -3; }
    shim_set_err("%s failed", what);
    return -1;
}

extern "C" BwaResidentSegment *bwa_shim_resident_reserve_pairs(BwaResidentCohort *c,
                                                               size_t n_reads,
                                                               size_t *first_out) {
    shim_clear_err();
    if (!c || !first_out) { shim_set_err("null arg"); return NULL; }
    ShimResidentSegment *sg = shim_resident_reserve_pairs(c->inner, n_reads, first_out);
    if (!sg) shim_set_err("resident_reserve_pairs failed (odd n_reads or OOM)");
    return reinterpret_cast<BwaResidentSegment *>(sg);
}
extern "C" BwaResidentSegment *bwa_shim_resident_reserve_singles(BwaResidentCohort *c,
                                                                 size_t n_reads,
                                                                 size_t *first_out) {
    shim_clear_err();
    if (!c || !first_out) { shim_set_err("null arg"); return NULL; }
    ShimResidentSegment *sg = shim_resident_reserve_singles(c->inner, n_reads, first_out);
    if (!sg) shim_set_err("resident_reserve_singles failed (OOM)");
    return reinterpret_cast<BwaResidentSegment *>(sg);
}
extern "C" int bwa_shim_resident_write_pair(BwaResidentSegment *sg, size_t i,
                                            const BwaReadPair *pair, size_t *added) {
    shim_clear_err();
    return resident_status(
        shim_resident_write_pair(shim_seg(sg), i, reinterpret_cast<const ShimReadPair *>(pair),
                                 added),
        "resident_write_pair");
}
extern "C" int bwa_shim_resident_write_single(BwaResidentSegment *sg, size_t i,
                                              const BwaSingleRead *single, size_t *added) {
    shim_clear_err();
    return resident_status(
        shim_resident_write_single(shim_seg(sg), i,
                                   reinterpret_cast<const ShimSingleRead *>(single), added),
        "resident_write_single");
}
extern "C" int bwa_shim_resident_write_pairs(BwaResidentSegment *sg, const BwaReadPair *pairs,
                                             size_t n, size_t *added) {
    shim_clear_err();
    return resident_status(
        shim_resident_write_pairs(shim_seg(sg), reinterpret_cast<const ShimReadPair *>(pairs), n,
                                  added),
        "resident_write_pairs");
}
extern "C" int bwa_shim_resident_write_singles(BwaResidentSegment *sg, const BwaSingleRead *reads,
                                               size_t n, size_t *added) {
    shim_clear_err();
    return resident_status(
        shim_resident_write_singles(shim_seg(sg), reinterpret_cast<const ShimSingleRead *>(reads),
                                    n, added),
        "resident_write_singles");
}
extern "C" int bwa_shim_resident_seed_extend(const BwaIndex *idx, const mem_opt_t *opts,
                                             BwaScratch *sc, BwaResidentSegment *sg) {
    shim_clear_err();
    if (!idx || !opts || !sc || !sg) { shim_set_err("null arg"); return -1; }
    if (!shim_opts_alignable(opts, "resident_seed_extend")) return -1;
    return resident_status(shim_resident_seed_extend(idx->fmi, opts, sc->inner, shim_seg(sg)),
                           "resident_seed_extend");
}
extern "C" int bwa_shim_resident_seed_extend_reps(const BwaIndex *idx, const mem_opt_t *opts,
                                                  BwaScratch *sc, BwaResidentSegment *sg,
                                                  const int64_t *reps, size_t n_pairs) {
    shim_clear_err();
    if (!idx || !opts || !sc || !sg) { shim_set_err("null arg"); return -1; }
    if (!shim_opts_alignable(opts, "resident_seed_extend_reps")) return -1;
    return resident_status(shim_resident_seed_extend_reps(idx->fmi, opts, sc->inner,
                                                          shim_seg(sg), reps, n_pairs),
                           "resident_seed_extend_reps");
}
extern "C" int bwa_shim_resident_resolve_memo(const BwaIndex *idx, const mem_opt_t *opts,
                                              BwaScratch *sc, BwaResidentCohort *c,
                                              BwaMemoStats *out) {
    shim_clear_err();
    if (!idx || !opts || !sc || !c || !out) { shim_set_err("null arg"); return -1; }
    if (!shim_opts_alignable(opts, "resident_resolve_memo")) return -1;
    ShimMemoStats st = { 0, 0, 0 };
    int rc = shim_resident_resolve_memo(idx->fmi, opts, sc->inner, c->inner, &st);
    /* Name the lifecycle violation: the Rust wrapper surfaces the message. */
    const char *why = rc == -3 ? "a pair range is not seed-extended"
                    : rc == -4 ? "a pair range was already emitted"
                    : rc == -5 ? "a duplicate mark names no pair of the cohort" : nullptr;
    if (why) {
        shim_set_err("resident_resolve_memo: %s; resident range lifecycle violated", why);
        rc = -3;
    } else {
        rc = resident_status(rc, "resident_resolve_memo");
    }
    out->dup_pairs = st.dup_pairs;
    out->copied = st.copied;
    out->fallback_aligned = st.fallback_aligned;
    return rc;
}
extern "C" int bwa_shim_resident_pestat_cohort(const BwaIndex *idx, const mem_opt_t *opts,
                                               const BwaResidentCohort *c, mem_pestat_t *out) {
    shim_clear_err();
    if (!idx || !opts || !c || !out) { shim_set_err("null arg"); return -1; }
    if (!shim_opts_alignable(opts, "resident_pestat_cohort")) return -1;
    return resident_status(shim_resident_pestat_cohort(idx->fmi, opts, c->inner, out),
                           "resident_pestat_cohort");
}
extern "C" int bwa_shim_resident_pair_emit(const BwaIndex *idx, const mem_opt_t *opts,
                                           BwaScratch *sc, BwaResidentSegment *sg,
                                           const mem_pestat_t *pestat, BwaIdBases ids,
                                           size_t origin_base, BwaRecordSinkFn sink,
                                           void *ctx) {
    shim_clear_err();
    if (!idx || !opts || !sc || !sg || !sink) { shim_set_err("null arg"); return -1; }
    if (!shim_opts_alignable(opts, "resident_pair_emit")) return -1;
    ShimIdBases sids = { ids.first_single_id, ids.first_pair_id };
    return resident_status(
        shim_resident_pair_emit(idx->fmi, opts, sc->inner, shim_seg(sg), pestat, sids,
                                origin_base, reinterpret_cast<ShimRecordSinkFn>(sink), ctx),
        "resident_pair_emit");
}
extern "C" int bwa_shim_resident_pair_emit_fields(const BwaIndex *idx, const mem_opt_t *opts,
                                                  BwaScratch *sc, BwaResidentSegment *sg,
                                                  const mem_pestat_t *pestat, BwaIdBases ids,
                                                  size_t origin_base, BwaFieldSinkFn sink,
                                                  void *ctx) {
    shim_clear_err();
    if (!idx || !opts || !sc || !sg || !sink) { shim_set_err("null arg"); return -1; }
    if (!shim_opts_alignable(opts, "resident_pair_emit_fields")) return -1;
    ShimIdBases sids = { ids.first_single_id, ids.first_pair_id };
    return resident_status(
        shim_resident_pair_emit_fields(idx->fmi, opts, sc->inner, shim_seg(sg), pestat, sids,
                                       origin_base, sink, ctx),
        "resident_pair_emit_fields");
}

extern "C" size_t bwa_shim_batch_n_records(const BwaBatch *b) {
    return b ? shim_align_out_n_recs(b->inner) : 0;
}
extern "C" size_t bwa_shim_batch_pair_idx(const BwaBatch *b, size_t rec) {
    return shim_align_out_pair_idx(b->inner, rec);
}
extern "C" const uint8_t *bwa_shim_batch_record_ptr(const BwaBatch *b, size_t rec) {
    return shim_align_out_rec_ptr(b->inner, rec);
}
extern "C" size_t bwa_shim_batch_record_len(const BwaBatch *b, size_t rec) {
    return shim_align_out_rec_len(b->inner, rec);
}
extern "C" void bwa_shim_batch_free(BwaBatch *b) {
    if (!b) return;
    shim_align_out_free(b->inner);
    free(b);
}
