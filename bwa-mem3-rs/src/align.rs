//! Read-pair input, seed/alignment batch handles, and the public align functions.

use crate::error::{shim_err, Error, Result};
use crate::index::BwaIndex;
use crate::opts::{MemOpts, MemPeStat, PhaseOpts};

/// A single read pair. Borrows its sequence and quality bytes; zero copies
/// across the FFI boundary.
#[derive(Debug, Clone, Copy)]
pub struct ReadPair<'a> {
    pub name_r1: &'a [u8],
    pub seq_r1: &'a [u8],
    pub qual_r1: Option<&'a [u8]>,
    pub name_r2: &'a [u8],
    pub seq_r2: &'a [u8],
    pub qual_r2: Option<&'a [u8]>,
}

/// Longest read name a BAM record can carry: `l_read_name` is a `u8` that
/// counts the trailing NUL, so the name itself tops out at 254 bytes. The shim
/// aborts the process on a longer one when it builds the record, so the name is
/// rejected up front instead.
const MAX_READ_NAME_LEN: usize = 254;

/// Reject a read name too long for a BAM record (see [`MAX_READ_NAME_LEN`]).
fn validate_read_name(name: &[u8]) -> Result<()> {
    if name.len() > MAX_READ_NAME_LEN {
        return Err(Error::InvalidInput(format!(
            "read name is {} bytes; BAM allows at most {MAX_READ_NAME_LEN}",
            name.len()
        )));
    }
    Ok(())
}

impl<'a> ReadPair<'a> {
    /// Reject input the shim cannot emit. A zero-length read is accepted: the
    /// bwa-mem3 CLI aligns it as unmapped (no seeds, SEQ/QUAL `*`), and the
    /// shim reaches the same record through the same kernels.
    pub fn validate(&self) -> Result<()> {
        validate_read_name(self.name_r1)?;
        validate_read_name(self.name_r2)?;
        if let Some(q) = self.qual_r1 {
            if q.len() != self.seq_r1.len() {
                return Err(Error::InvalidInput(format!(
                    "R1 qual/seq length mismatch: {} vs {}",
                    q.len(),
                    self.seq_r1.len()
                )));
            }
        }
        if let Some(q) = self.qual_r2 {
            if q.len() != self.seq_r2.len() {
                return Err(Error::InvalidInput(format!(
                    "R2 qual/seq length mismatch: {} vs {}",
                    q.len(),
                    self.seq_r2.len()
                )));
            }
        }
        Ok(())
    }
}

fn validate_all(pairs: &[ReadPair<'_>]) -> Result<()> {
    for (i, p) in pairs.iter().enumerate() {
        p.validate().map_err(|e| match e {
            Error::InvalidInput(m) => Error::InvalidInput(format!("pair {i}: {m}")),
            other => other,
        })?;
    }
    Ok(())
}

/// Reject a split-phase handle used with a different index than the one it was
/// seeded against: its regions hold coordinates into that index's reference,
/// and reading them against another aborts or reads it out of bounds.
fn check_same_index(seeded_against: u64, idx: &BwaIndex, what: &str) -> Result<()> {
    if seeded_against == idx.id() {
        Ok(())
    } else {
        Err(Error::InvalidInput(format!(
            "{what}: these regions were seeded against a different BwaIndex"
        )))
    }
}

/// Everything an alignment entry point checks about `opts` and `idx` before
/// aligning: the option checks `bwa-mem3 mem` makes
/// ([`MemOpts::validate_for_alignment`]), judged on the options as they stand,
/// then a bisulfite mode/index mismatch. `MemOpts::set_meth` only sets a flag;
/// it must be paired with a meth dual index ([`BwaIndex::load_meth`]). Aligning
/// meth-mode reads against a plain index (or vice versa) would silently produce
/// wrong output (projected reads against an unconverted index, or spurious
/// `XR`/`XG`/`XM` tags), so we fail fast instead.
pub(crate) fn check_alignment_preconditions(idx: &BwaIndex, opts: &MemOpts) -> Result<()> {
    // The options as they stand now, whatever order the setters ran in: the
    // apply-time check alone can be skipped or undone by a later setter.
    opts.validate_for_alignment()?;
    match (opts.meth(), idx.is_meth()) {
        (true, false) => Err(Error::InvalidInput(
            "opts have --meth enabled but the index is not a meth dual index \
             (load it with BwaIndex::load_meth)"
                .into(),
        )),
        (false, true) => Err(Error::InvalidInput(
            "the index is a meth dual index but opts do not have --meth enabled \
             (call MemOpts::set_meth(true))"
                .into(),
        )),
        _ => Ok(()),
    }
}

/// The C view of one pair, borrowing `p`'s bytes (no copy).
pub(crate) fn c_pair(p: &ReadPair<'_>) -> bwa_mem3_sys::BwaReadPair {
    bwa_mem3_sys::BwaReadPair {
        r1_name: p.name_r1.as_ptr().cast::<std::ffi::c_char>(),
        r1_name_len: p.name_r1.len(),
        r1_seq: p.seq_r1.as_ptr(),
        r1_seq_len: p.seq_r1.len(),
        r1_qual: p.qual_r1.map_or(std::ptr::null(), <[u8]>::as_ptr),
        r2_name: p.name_r2.as_ptr().cast::<std::ffi::c_char>(),
        r2_name_len: p.name_r2.len(),
        r2_seq: p.seq_r2.as_ptr(),
        r2_seq_len: p.seq_r2.len(),
        r2_qual: p.qual_r2.map_or(std::ptr::null(), <[u8]>::as_ptr),
    }
}

fn to_c_pairs(pairs: &[ReadPair<'_>]) -> Vec<bwa_mem3_sys::BwaReadPair> {
    pairs.iter().map(c_pair).collect()
}

/// Phase-1 opaque handle: the seeds (chains) for a batch of read pairs.
///
/// Send across threads; a single thread consumes it via [`extend_batch`].
pub struct Seeds {
    handle: *mut bwa_mem3_sys::BwaSeeds,
    /// The options these seeds were made with; `extend_batch` must match.
    opts: PhaseOpts,
    /// The [`BwaIndex::id`] these seeds were made against.
    index_id: u64,
}

impl Drop for Seeds {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe { bwa_mem3_sys::bwa_shim_seeds_free(self.handle) };
        }
    }
}

// SAFETY: Seeds owns all its memory with no aliasing back into the shared
// index or options. NOT Sync — consumed by extend_batch.
unsafe impl Send for Seeds {}

/// A single packed BAM record, per the BAM spec:
/// `[u32 le block_size][block_size bytes of record data]`.
///
/// The accessors decode the fixed-width core fields that follow `block_size`,
/// through [`body`](Self::body). `bytes` must include the `block_size`
/// prefix: a [`RecordSink`] body has none, so decode one with [`RecordBody`]
/// instead of wrapping it in a `Record`, which would read every field 4 bytes
/// off.
///
/// # Panics
///
/// Every accessor panics if `bytes` is shorter than the 4-byte `block_size`
/// plus the 32-byte core, or if `block_size` is not `bytes.len() - 4`. A
/// record from an [`AlignmentBatch`] is never either.
#[derive(Debug, Clone, Copy)]
pub struct Record<'a> {
    /// Which input pair (index into the batch) produced this record.
    pub pair_idx: usize,
    pub bytes: &'a [u8],
}

impl<'a> Record<'a> {
    /// The record without its `block_size` prefix, for the core-field
    /// accessors.
    ///
    /// # Panics
    ///
    /// If `bytes` is shorter than the 4-byte `block_size` plus the 32-byte
    /// core, or if `block_size` is not `bytes.len() - 4` (as when `bytes` is
    /// a [`RecordSink`] body, which has no prefix: use [`RecordBody`]).
    #[must_use]
    pub fn body(&self) -> RecordBody<'a> {
        let len = self.bytes.len();
        assert!(
            len >= 4 + CORE_LEN,
            "packed BAM record of {len} bytes is shorter than block_size plus its \
             {CORE_LEN}-byte core"
        );
        let block_size = u32::from_le_bytes(self.bytes[..4].try_into().unwrap());
        assert!(
            usize::try_from(block_size).is_ok_and(|b| b == len - 4),
            "packed BAM record of {len} bytes has block_size {block_size}, not {}; \
             a RecordSink body has no block_size prefix, so decode it with RecordBody",
            len - 4
        );
        RecordBody::new(&self.bytes[4..])
    }

    /// See [`RecordBody::flags`].
    #[must_use]
    pub fn flags(&self) -> u16 {
        self.body().flags()
    }

    /// See [`RecordBody::mapping_quality`].
    #[must_use]
    pub fn mapping_quality(&self) -> Option<u8> {
        self.body().mapping_quality()
    }

    /// See [`RecordBody::reference_sequence_id`].
    #[must_use]
    pub fn reference_sequence_id(&self) -> Option<usize> {
        self.body().reference_sequence_id()
    }

    /// See [`RecordBody::alignment_start`]. 0-based, unlike noodles'.
    #[must_use]
    pub fn alignment_start(&self) -> Option<usize> {
        self.body().alignment_start()
    }

    /// See [`RecordBody::mate_reference_sequence_id`].
    #[must_use]
    pub fn mate_reference_sequence_id(&self) -> Option<usize> {
        self.body().mate_reference_sequence_id()
    }

    /// See [`RecordBody::mate_alignment_start`]. 0-based, unlike noodles'.
    #[must_use]
    pub fn mate_alignment_start(&self) -> Option<usize> {
        self.body().mate_alignment_start()
    }

    /// See [`RecordBody::template_length`].
    #[must_use]
    pub fn template_length(&self) -> i32 {
        self.body().template_length()
    }
}

/// Length of the fixed-width core at the start of a BAM record body.
const CORE_LEN: usize = 32;

/// A packed BAM record body: the record without its `u32 block_size` prefix,
/// as a [`RecordSink`] receives it and [`RecordVec`] stores it. Decodes the
/// fixed-width core fields; [`Record`] delegates to it.
///
/// The names follow noodles-bam's record accessors, but positions are 0-based
/// `usize`, where noodles returns a 1-based `Position`. They map onto
/// [`AlignedFields`](crate::AlignedFields) as `flags` = `flag`,
/// `mapping_quality` = `mapq`, `reference_sequence_id` = `tid`,
/// `alignment_start` = `pos`, `mate_reference_sequence_id` = `next_tid`,
/// `mate_alignment_start` = `next_pos` and `template_length` = `tlen`, with
/// negative ids and positions and MAPQ 255 mapped to `None`.
///
/// # Panics
///
/// Every accessor panics if the body is shorter than its 32-byte core.
#[derive(Debug, Clone, Copy)]
pub struct RecordBody<'a> {
    bytes: &'a [u8],
}

impl<'a> RecordBody<'a> {
    /// Wrap a record body (no `block_size` prefix). The length is checked by
    /// each accessor, not here.
    #[must_use]
    pub fn new(bytes: &'a [u8]) -> Self {
        Self { bytes }
    }

    /// The 16-bit FLAG.
    #[must_use]
    pub fn flags(&self) -> u16 {
        let core = self.core();
        u16::from_le_bytes([core[14], core[15]])
    }

    /// MAPQ, or `None` when unavailable (255).
    #[must_use]
    pub fn mapping_quality(&self) -> Option<u8> {
        match self.core()[9] {
            255 => None,
            mapq => Some(mapq),
        }
    }

    /// The reference sequence id, or `None` when negative (the spec's `-1`,
    /// unplaced). An unmapped read placed at its mate carries the mate's id.
    #[must_use]
    pub fn reference_sequence_id(&self) -> Option<usize> {
        self.non_negative_at(0)
    }

    /// The 0-based leftmost position, or `None` when negative (the spec's
    /// `-1`, unplaced). An unmapped read placed at its mate carries the mate's
    /// position.
    #[must_use]
    pub fn alignment_start(&self) -> Option<usize> {
        self.non_negative_at(4)
    }

    /// The mate's reference sequence id (RNEXT), or `None` when negative (the
    /// spec's `-1`, unplaced). An unmapped mate placed at this read reports
    /// this read's id, so `Some` does not mean the mate is mapped: check FLAG
    /// `0x8`.
    #[must_use]
    pub fn mate_reference_sequence_id(&self) -> Option<usize> {
        self.non_negative_at(20)
    }

    /// The mate's 0-based leftmost position (PNEXT), or `None` when negative
    /// (the spec's `-1`, unplaced). An unmapped mate placed at this read
    /// reports this read's position, so `Some` does not mean the mate is
    /// mapped: check FLAG `0x8`.
    #[must_use]
    pub fn mate_alignment_start(&self) -> Option<usize> {
        self.non_negative_at(24)
    }

    /// The signed observed template length (TLEN), `0` when unavailable.
    #[must_use]
    pub fn template_length(&self) -> i32 {
        self.i32_at(28)
    }

    fn core(&self) -> &'a [u8; CORE_LEN] {
        assert!(
            self.bytes.len() >= CORE_LEN,
            "packed BAM record body of {} bytes is shorter than its {CORE_LEN}-byte core",
            self.bytes.len()
        );
        self.bytes[..CORE_LEN].try_into().unwrap()
    }

    fn i32_at(&self, offset: usize) -> i32 {
        i32::from_le_bytes(self.core()[offset..offset + 4].try_into().unwrap())
    }

    fn non_negative_at(&self, offset: usize) -> Option<usize> {
        usize::try_from(self.i32_at(offset)).ok()
    }
}

/// Phase-2 output: packed BAM records from one batch of aligned pairs.
pub struct AlignmentBatch {
    handle: *mut bwa_mem3_sys::BwaBatch,
}

impl AlignmentBatch {
    pub fn len(&self) -> usize {
        unsafe { bwa_mem3_sys::bwa_shim_batch_n_records(self.handle) }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Record `i`, in emission order.
    ///
    /// # Panics
    ///
    /// If `i >= self.len()`.
    #[must_use]
    pub fn get(&self, i: usize) -> Record<'_> {
        let n = self.len();
        assert!(i < n, "record index {i} out of bounds for a batch of {n}");
        self.record_at(i)
    }

    /// Record `i` without the bounds check; `i` must be below `len()`.
    fn record_at(&self, i: usize) -> Record<'_> {
        let pair_idx = unsafe { bwa_mem3_sys::bwa_shim_batch_pair_idx(self.handle, i) };
        let ptr = unsafe { bwa_mem3_sys::bwa_shim_batch_record_ptr(self.handle, i) };
        let len = unsafe { bwa_mem3_sys::bwa_shim_batch_record_len(self.handle, i) };
        let bytes = unsafe { std::slice::from_raw_parts(ptr, len) };
        Record { pair_idx, bytes }
    }

    pub fn iter(&self) -> impl Iterator<Item = Record<'_>> + '_ {
        (0..self.len()).map(move |i| self.record_at(i))
    }

    /// Group records by source pair index. Allocates one `Vec` per pair.
    #[must_use]
    pub fn by_pair(&self) -> Vec<Vec<Record<'_>>> {
        let n = self.iter().map(|r| r.pair_idx).max().map_or(0, |m| m + 1);
        let mut out: Vec<Vec<Record<'_>>> = (0..n).map(|_| Vec::new()).collect();
        for r in self.iter() {
            out[r.pair_idx].push(r);
        }
        out
    }
}

impl Drop for AlignmentBatch {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe { bwa_mem3_sys::bwa_shim_batch_free(self.handle) };
        }
    }
}

unsafe impl Send for AlignmentBatch {}

/// Phase 1: seed the batch. [`extend_batch`] must be given the same options
/// (only the MD mode and the paired-end flag may change); other options return
/// [`Error::InvalidOpts`].
pub fn seed_batch(idx: &BwaIndex, opts: &MemOpts, pairs: &[ReadPair<'_>]) -> Result<Seeds> {
    validate_all(pairs)?;
    check_alignment_preconditions(idx, opts)?;
    let c_pairs = to_c_pairs(pairs);
    let handle = unsafe {
        bwa_mem3_sys::bwa_shim_seed_batch(idx.raw(), opts.as_ptr(), c_pairs.as_ptr(), c_pairs.len())
    };
    if handle.is_null() {
        return Err(shim_err("seed_batch"));
    }
    Ok(Seeds {
        handle,
        opts: opts.phase_snapshot(),
        index_id: idx.id(),
    })
}

/// Phase 2: extend seeds to full alignments. Consumes `seeds`, even when it
/// returns an error: after an [`Error::InvalidOpts`] for options that differ
/// from `seed_batch`'s, seed the batch again before retrying.
pub fn extend_batch(
    idx: &BwaIndex,
    opts: &MemOpts,
    seeds: Seeds,
    pairs: &[ReadPair<'_>],
    pestat_in: Option<&MemPeStat>,
) -> Result<(AlignmentBatch, MemPeStat)> {
    validate_all(pairs)?;
    // `Seeds` does not borrow `opts`, so they may have changed since
    // `seed_batch`; check them before the seeds are handed to the shim.
    check_alignment_preconditions(idx, opts)?;
    opts.check_phase(&seeds.opts, "extend_batch")?;
    check_same_index(seeds.index_id, idx, "extend_batch")?;
    let c_pairs = to_c_pairs(pairs);
    let mut pestat_out = MemPeStat::zero()?;

    // Transfer seeds ownership to the shim; null the wrapper's handle so its
    // Drop (which skips a null handle) doesn't double-free, while the rest of
    // the wrapper is still dropped.
    let mut seeds = seeds;
    let s_handle = std::mem::replace(&mut seeds.handle, std::ptr::null_mut());
    drop(seeds);

    let batch = unsafe {
        bwa_mem3_sys::bwa_shim_extend_batch(
            idx.raw(),
            opts.as_ptr(),
            s_handle,
            c_pairs.as_ptr(),
            c_pairs.len(),
            pestat_in.map_or(std::ptr::null(), MemPeStat::as_ptr),
            pestat_out.as_mut_ptr(),
        )
    };
    if batch.is_null() {
        return Err(shim_err("extend_batch"));
    }
    Ok((AlignmentBatch { handle: batch }, pestat_out))
}

/// Convenience: seed + extend in one call.
pub fn align_batch(
    idx: &BwaIndex,
    opts: &MemOpts,
    pairs: &[ReadPair<'_>],
    pestat_in: Option<&MemPeStat>,
) -> Result<(AlignmentBatch, MemPeStat)> {
    validate_all(pairs)?;
    check_alignment_preconditions(idx, opts)?;
    let c_pairs = to_c_pairs(pairs);
    let mut pestat_out = MemPeStat::zero()?;

    let batch = unsafe {
        bwa_mem3_sys::bwa_shim_align_batch(
            idx.raw(),
            opts.as_ptr(),
            c_pairs.as_ptr(),
            c_pairs.len(),
            pestat_in.map_or(std::ptr::null(), MemPeStat::as_ptr),
            pestat_out.as_mut_ptr(),
        )
    };
    if batch.is_null() {
        return Err(shim_err("align_batch"));
    }
    Ok((AlignmentBatch { handle: batch }, pestat_out))
}

/// Estimate the insert-size model from a pilot batch. Discards alignments.
pub fn estimate_pestat(
    idx: &BwaIndex,
    opts: &MemOpts,
    pairs: &[ReadPair<'_>],
) -> Result<MemPeStat> {
    validate_all(pairs)?;
    check_alignment_preconditions(idx, opts)?;
    let c_pairs = to_c_pairs(pairs);
    let mut pestat_out = MemPeStat::zero()?;
    let rc = unsafe {
        bwa_mem3_sys::bwa_shim_estimate_pestat(
            idx.raw(),
            opts.as_ptr(),
            c_pairs.as_ptr(),
            c_pairs.len(),
            pestat_out.as_mut_ptr(),
        )
    };
    if rc != 0 {
        return Err(shim_err("estimate_pestat"));
    }
    Ok(pestat_out)
}

impl MemPeStat {
    /// Insert-size model for one `-K` cohort: `mem_pestat` once over the
    /// paired reads of every batch in `regs` (singles are ignored), exactly as
    /// `bwa-mem3 mem` computes it per chunk (`bwamem.cpp:3030-3050`). Feed the
    /// result to every [`pair_emit`] of the same cohort.
    pub fn infer_cohort(idx: &BwaIndex, opts: &MemOpts, regs: &[AlnRegs]) -> Result<Self> {
        check_alignment_preconditions(idx, opts)?;
        let now = opts.phase_snapshot();
        for r in regs {
            now.check_against(&r.opts, "infer_cohort")?;
            check_same_index(r.index_id, idx, "infer_cohort")?;
        }
        let mut out = Self::zero()?;
        let raw: Vec<*const bwa_mem3_sys::BwaRegs> = regs.iter().map(|r| r.raw()).collect();
        // SAFETY: `idx.raw()`/`opts.as_ptr()` are valid for the call; `raw`
        // holds `raw.len()` live `BwaRegs` pointers (each owned elsewhere by
        // its `AlnRegs`, still alive for the duration of this call since we
        // only borrowed them); `out.as_mut_ptr()` is a live `mem_pestat_t[4]`
        // owned by `out`.
        let rc = unsafe {
            bwa_mem3_sys::bwa_shim_pestat_cohort(
                idx.raw(),
                opts.as_ptr(),
                raw.as_ptr(),
                raw.len(),
                out.as_mut_ptr(),
            )
        };
        if rc != 0 {
            return Err(shim_err("pestat_cohort"));
        }
        Ok(out)
    }
}

// ---------------------------------------------------------------------------
// Three-phase API: seed_extend -> MemPeStat::infer_cohort -> pair_emit
// ---------------------------------------------------------------------------

/// A single-end read. Borrows its bytes; zero copies across the FFI boundary.
#[derive(Debug, Clone, Copy)]
pub struct SingleRead<'a> {
    pub name: &'a [u8],
    pub seq: &'a [u8],
    pub qual: Option<&'a [u8]>,
}

impl SingleRead<'_> {
    /// Same rules as [`ReadPair::validate`]: a zero-length read is accepted and
    /// emitted as unmapped, as the bwa-mem3 CLI does.
    pub fn validate(&self) -> Result<()> {
        validate_read_name(self.name)?;
        if let Some(q) = self.qual {
            if q.len() != self.seq.len() {
                return Err(Error::InvalidInput(format!(
                    "qual/seq length mismatch: {} vs {}",
                    q.len(),
                    self.seq.len()
                )));
            }
        }
        Ok(())
    }
}

/// One work item for [`seed_extend`]: pairs followed by singles. Either slice
/// may be empty. bwa-mem3 `-p` processes a cohort's single-end group and its
/// paired group separately (`fastmap.cpp:908-958`); a `ReadBatch` is one
/// slice of one of those groups, or of both.
#[derive(Debug, Clone, Copy)]
pub struct ReadBatch<'a> {
    pub pairs: &'a [ReadPair<'a>],
    pub singles: &'a [SingleRead<'a>],
}

impl ReadBatch<'_> {
    fn validate(&self) -> Result<()> {
        validate_all(self.pairs)?;
        for (i, s) in self.singles.iter().enumerate() {
            s.validate().map_err(|e| match e {
                Error::InvalidInput(m) => Error::InvalidInput(format!("single {i}: {m}")),
                other => other,
            })?;
        }
        Ok(())
    }
}

/// The C view of one single-end read, borrowing `s`'s bytes (no copy).
pub(crate) fn c_single(s: &SingleRead<'_>) -> bwa_mem3_sys::BwaSingleRead {
    bwa_mem3_sys::BwaSingleRead {
        name: s.name.as_ptr().cast::<std::ffi::c_char>(),
        name_len: s.name.len(),
        seq: s.seq.as_ptr(),
        seq_len: s.seq.len(),
        qual: s.qual.map_or(std::ptr::null(), <[u8]>::as_ptr),
    }
}

fn to_c_singles(singles: &[SingleRead<'_>]) -> Vec<bwa_mem3_sys::BwaSingleRead> {
    singles.iter().map(c_single).collect()
}

/// Per-thread reusable scratch (~24 MB of SIMD buffers after first use). Create
/// one per worker thread and pass it to every [`seed_extend`] / [`pair_emit`]
/// on that thread. `Send` so a pool can migrate it; not `Sync`.
pub struct AlignScratch {
    pub(crate) handle: *mut bwa_mem3_sys::BwaScratch,
}

/// Reads per bwa-mem3 kernel batch (`BATCH_SIZE` in the vendored `macro.h`:
/// 1024 on aarch64, 512 elsewhere). The shim runs each seed, extension and
/// mate-rescue kernel call on one such batch, as the CLI's workers do, so a
/// caller splitting a `-K` chunk into sub-batches should size them in
/// multiples of it. Not to be confused with a [`ReadBatch`] or `-K`.
#[must_use]
pub fn kernel_batch_size() -> usize {
    // SAFETY: a pure query with no preconditions.
    unsafe { bwa_mem3_sys::bwa_shim_kernel_batch_size() }
}

impl AlignScratch {
    /// The kernel thread slot this scratch runs bwa-mem3's kernels in. Test
    /// hook: up to 256 scratches alive together get distinct slots, spread so
    /// that concurrent workers do not write the same profiling-counter line;
    /// beyond 256 they share.
    #[doc(hidden)]
    #[must_use]
    pub fn tid_slot(&self) -> usize {
        // SAFETY: `handle` is a live scratch owned by `self`; the query reads
        // one field and has no other preconditions.
        let tid = unsafe { bwa_mem3_sys::bwa_shim_scratch_tid(self.handle) };
        usize::try_from(tid).expect("a live scratch has a slot")
    }

    pub fn new() -> Result<Self> {
        // SAFETY: `bwa_shim_scratch_new` is an opaque C allocator with no
        // preconditions; it returns null on failure, which we check below
        // before ever treating the result as a valid handle.
        let handle = unsafe { bwa_mem3_sys::bwa_shim_scratch_new() };
        if handle.is_null() {
            return Err(shim_err("scratch_new"));
        }
        Ok(Self { handle })
    }
}

impl Drop for AlignScratch {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            // SAFETY: `self.handle` is a valid non-null handle produced by
            // `bwa_shim_scratch_new`, owned exclusively by `self`, and this
            // is the only place it is freed -- `Drop` runs at most once.
            unsafe { bwa_mem3_sys::bwa_shim_scratch_free(self.handle) };
        }
    }
}

// SAFETY: the scratch is a bare opaque C heap allocation the shim only ever
// touches through the `&mut AlignScratch` FFI calls below (`seed_extend`,
// `pair_emit`); it holds no pointers into caller memory that must outlive a
// single call. Moving the whole allocation to another thread (Send) is sound;
// concurrent access from two threads (Sync) is not, since the C-side buffers
// are mutated in place with no internal locking -- callers must give each
// worker thread its own `AlignScratch`.
unsafe impl Send for AlignScratch {}

/// Phase-1 output for one [`ReadBatch`]: the copied reads plus every read's
/// candidate alignments. Consumed by [`pair_emit`]; contributes to
/// [`MemPeStat::infer_cohort`] by reference.
pub struct AlnRegs {
    handle: *mut bwa_mem3_sys::BwaRegs,
    n_pairs: usize,
    n_singles: usize,
    /// The options these regions were seeded with; every later phase must
    /// match.
    opts: PhaseOpts,
    /// The [`BwaIndex::id`] these regions were seeded against.
    index_id: u64,
}

impl AlnRegs {
    #[must_use]
    pub fn n_pairs(&self) -> usize {
        self.n_pairs
    }
    #[must_use]
    pub fn n_singles(&self) -> usize {
        self.n_singles
    }
    /// Bytes this handle holds on the C heap (read copies + alnreg arrays).
    #[must_use]
    pub fn heap_bytes(&self) -> usize {
        // SAFETY: `self.handle` is a valid non-null handle produced by
        // `bwa_shim_seed_extend`, owned by `self` for at least the duration
        // of this read-only call.
        unsafe { bwa_mem3_sys::bwa_shim_regs_heap_bytes(self.handle) }
    }

    pub(crate) fn raw(&self) -> *const bwa_mem3_sys::BwaRegs {
        self.handle
    }
}

impl Drop for AlnRegs {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            // SAFETY: `self.handle` is a valid non-null handle produced by
            // `bwa_shim_seed_extend`, owned exclusively by `self`, and this
            // is the only place it is freed -- `Drop` runs at most once.
            unsafe { bwa_mem3_sys::bwa_shim_regs_free(self.handle) };
        }
    }
}

// SAFETY: owns all of its memory (copied read bytes + alnreg arrays) with no
// aliasing back into the shared `BwaIndex` or caller buffers, so handing the
// whole allocation to another thread (Send) is sound. Not Sync: the C struct
// has no internal synchronization, so two threads must not share a `&AlnRegs`
// while one of them holds it long enough to matter (in practice access is
// always through an owning `&mut`/by-value handoff, e.g. into `pair_emit`).
unsafe impl Send for AlnRegs {}

/// Phase 1: seed + single-end-extend every read of `batch` (bwa-mem3's fused
/// `worker_bwt_aln`). Per-read independent, so a cohort may be split into any
/// number of batches on any number of threads without changing output.
///
/// [`MemPeStat::infer_cohort`] and [`pair_emit`] must be given the same
/// options as the `seed_extend` that made each [`AlnRegs`] (only the MD mode
/// and the paired-end flag may change); other options return [`Error::InvalidOpts`].
pub fn seed_extend(
    idx: &BwaIndex,
    opts: &MemOpts,
    scratch: &mut AlignScratch,
    batch: &ReadBatch<'_>,
) -> Result<AlnRegs> {
    batch.validate()?;
    check_alignment_preconditions(idx, opts)?;
    let c_pairs = to_c_pairs(batch.pairs);
    let c_singles = to_c_singles(batch.singles);
    let c_batch = bwa_mem3_sys::BwaReadBatch {
        pairs: c_pairs.as_ptr(),
        n_pairs: c_pairs.len(),
        singles: c_singles.as_ptr(),
        n_singles: c_singles.len(),
    };
    // SAFETY: `idx.raw()`/`opts.as_ptr()` are valid for the call; `scratch.handle`
    // is a live `BwaScratch` owned by `scratch`; `c_batch` points at `c_pairs`/
    // `c_singles`, which outlive this call (they are dropped after it returns).
    let handle = unsafe {
        bwa_mem3_sys::bwa_shim_seed_extend(idx.raw(), opts.as_ptr(), scratch.handle, &c_batch)
    };
    if handle.is_null() {
        return Err(shim_err("seed_extend"));
    }
    Ok(AlnRegs {
        handle,
        n_pairs: batch.pairs.len(),
        n_singles: batch.singles.len(),
        opts: opts.phase_snapshot(),
        index_id: idx.id(),
    })
}

/// Global read ordinals for one batch, reproducing bwa-mem3's `worker_sam`
/// ids (`bwamem.cpp:2795-2884`): pair `i` gets `first_pair_id + i` (the CLI's
/// `(n_processed >> 1) + pos`), single `i` gets `first_single_id + i` (the
/// CLI's `n_processed + i`). For a `-p` cohort whose first read is global read
/// `base` with `n_se` singles classified before the pairs
/// (`fastmap.cpp:924-944`): `first_single_id = base + singles_before_this_batch`,
/// `first_pair_id = ((base + n_se) >> 1) + pairs_before_this_batch`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct IdBases {
    pub first_single_id: u64,
    pub first_pair_id: u64,
}

/// Which input read a record came from (index into the batch's `pairs` or
/// `singles`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RecordOrigin {
    Pair(usize),
    Single(usize),
}

/// Receives packed BAM record **bodies** (no `u32 block_size` prefix) as they
/// are emitted, in input order: pairs (R1 side then R2 side, primary then
/// supplementary), then singles. Decode a body's core fields with
/// [`RecordBody`].
///
/// # Contract
///
/// `body` is a borrow from the shim's internal buffers, valid **only** for the
/// duration of this call -- copy it (as [`RecordVec`] does) if it must outlive
/// the call. `emit` is free to panic; [`pair_emit`] catches the unwind at the
/// FFI boundary and re-raises it once the underlying C call has returned, so a
/// panicking sink is sound (no unwind ever crosses the `extern "C"` frame) but
/// still surfaces to the `pair_emit` caller exactly as an ordinary panic would.
pub trait RecordSink {
    fn emit(&mut self, origin: RecordOrigin, body: &[u8]);
}

/// The simplest sink: owned copies in emission order.
#[derive(Default, Debug)]
pub struct RecordVec {
    pub records: Vec<(RecordOrigin, Vec<u8>)>,
}

impl RecordSink for RecordVec {
    fn emit(&mut self, origin: RecordOrigin, body: &[u8]) {
        self.records.push((origin, body.to_vec()));
    }
}

/// Trampoline state: the caller's sink plus, if `emit` unwound, the caught
/// panic payload to resume after the C call stack has unwound normally.
/// Shared by the packed ([`RecordSink`]) and structured
/// ([`AlignedFieldsSink`](crate::AlignedFieldsSink)) trampolines.
pub(crate) struct SinkCtx<'a, S: ?Sized> {
    pub(crate) sink: &'a mut S,
    pub(crate) panic: Option<Box<dyn std::any::Any + Send + 'static>>,
}

impl<S: ?Sized> SinkCtx<'_, S> {
    /// Run `f` against the sink unless an earlier call already panicked,
    /// catching (and stashing) any panic so it never unwinds across the
    /// calling `extern "C"` frame. The C call stack cannot unwind, so after a
    /// panic the trampoline keeps returning normally for the remaining records
    /// and the caller resumes the panic once the shim call itself returns.
    /// `AssertUnwindSafe` is fine because after a caught panic the sink is
    /// never touched again.
    pub(crate) fn emit_catching(&mut self, f: impl FnOnce(&mut S)) {
        if self.panic.is_some() {
            return;
        }
        let sink = &mut *self.sink;
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(move || f(sink)));
        if let Err(payload) = outcome {
            self.panic = Some(payload);
        }
    }
}

/// Map the shim's `origin_kind`/`origin_idx` pair to a [`RecordOrigin`].
pub(crate) fn record_origin(origin_kind: u32, origin_idx: usize) -> RecordOrigin {
    if origin_kind == bwa_mem3_sys::BWA_ORIGIN_SINGLE {
        RecordOrigin::Single(origin_idx)
    } else {
        RecordOrigin::Pair(origin_idx)
    }
}

/// C -> Rust trampoline for [`RecordSink`], passed to `bwa_shim_pair_emit` as
/// its `BwaRecordSinkFn`.
///
/// # Safety
///
/// The caller (`pair_emit`) must pass `ctx` as `&mut SinkCtx` cast to
/// `*mut c_void`, kept alive for the whole `bwa_shim_pair_emit` call, and must
/// not alias it elsewhere during that call. `body` must point at `body_len`
/// initialized, readable bytes that stay valid for the duration of this call
/// only (the shim's own contract for `BwaRecordSinkFn`).
pub(crate) unsafe extern "C" fn sink_trampoline(
    ctx: *mut std::ffi::c_void,
    origin_kind: u32,
    origin_idx: usize,
    body: *const u8,
    body_len: usize,
) {
    // SAFETY: see the function's `# Safety` section -- `ctx` is a live
    // `&mut SinkCtx` for the duration of this call.
    let ctx = unsafe { &mut *ctx.cast::<SinkCtx<'_, dyn RecordSink>>() };
    // SAFETY: see the function's `# Safety` section -- `body`/`body_len`
    // describe a valid slice for the duration of this call.
    let bytes = unsafe { std::slice::from_raw_parts(body, body_len) };
    let origin = record_origin(origin_kind, origin_idx);
    // Panics must not unwind across this `extern "C"` frame: with
    // `panic = "unwind"` that is UB, and with `panic = "abort"` it would take
    // down the process before the caller ever sees `pair_emit`'s `Result`.
    ctx.emit_catching(|sink| sink.emit(origin, bytes));
}

/// Phase 3: pairing + mate rescue + primary marking + emission (bwa-mem3's
/// `worker_sam`) for one batch. `pestat` is the cohort model from
/// [`MemPeStat::infer_cohort`]; it may be `None` only for a batch without
/// pairs. Consumes `regs`, even when it returns an error: after an
/// [`Error::InvalidOpts`] for options that differ from `seed_extend`'s, seed
/// the batch again before retrying.
pub fn pair_emit(
    idx: &BwaIndex,
    opts: &MemOpts,
    scratch: &mut AlignScratch,
    regs: AlnRegs,
    pestat: Option<&MemPeStat>,
    ids: IdBases,
    sink: &mut dyn RecordSink,
) -> Result<()> {
    if regs.n_pairs > 0 && pestat.is_none() {
        return Err(Error::InvalidInput(
            "pair_emit: a batch with pairs requires the cohort pestat".into(),
        ));
    }
    // `AlnRegs` does not borrow `opts`, so they may have changed since
    // `seed_extend`; check them before the regions are handed to the shim.
    check_alignment_preconditions(idx, opts)?;
    opts.check_phase(&regs.opts, "pair_emit")?;
    check_same_index(regs.index_id, idx, "pair_emit")?;
    // Ownership of the C allocation moves to the shim, which frees it on
    // every return path (see `bwa_shim_pair_emit`'s contract); null the Rust
    // wrapper's handle so its `Drop` (which skips a null handle) doesn't
    // double-free, while the rest of the wrapper is still dropped.
    let mut regs = regs;
    let handle = std::mem::replace(&mut regs.handle, std::ptr::null_mut());
    drop(regs);

    let mut sink_ctx = SinkCtx { sink, panic: None };
    let ctx_ptr = std::ptr::addr_of_mut!(sink_ctx).cast::<std::ffi::c_void>();

    // SAFETY: `idx`/`opts`/`scratch.handle` are valid for the call; `handle`
    // is the `BwaRegs` we just took ownership of and forgot above, consumed
    // by the shim on every path; `sink_trampoline`/`ctx_ptr` satisfy
    // `sink_trampoline`'s safety contract (`ctx_ptr` outlives this call and is
    // not aliased elsewhere during it).
    let rc = unsafe {
        bwa_mem3_sys::bwa_shim_pair_emit(
            idx.raw(),
            opts.as_ptr(),
            scratch.handle,
            handle,
            pestat.map_or(std::ptr::null(), MemPeStat::as_ptr),
            bwa_mem3_sys::BwaIdBases {
                first_single_id: ids.first_single_id,
                first_pair_id: ids.first_pair_id,
            },
            Some(sink_trampoline),
            ctx_ptr,
        )
    };

    if let Some(payload) = sink_ctx.panic {
        // The C call stack has already unwound normally (sink_trampoline
        // never let a panic cross it); re-raise it now so a panicking sink
        // still looks like an ordinary panic to `pair_emit`'s caller.
        std::panic::resume_unwind(payload);
    }
    if rc != 0 {
        return Err(shim_err("pair_emit"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;

    #[rstest]
    #[case::empty_r1(b"", None, b"ACGT", None)]
    #[case::empty_r2(b"ACGT", None, b"", None)]
    #[case::both_empty(b"", None, b"", None)]
    #[case::empty_with_empty_qual(b"", Some(b"".as_slice()), b"ACGT", Some(b"IIII".as_slice()))]
    fn empty_seq_accepted(
        #[case] seq_r1: &[u8],
        #[case] qual_r1: Option<&[u8]>,
        #[case] seq_r2: &[u8],
        #[case] qual_r2: Option<&[u8]>,
    ) {
        let p = ReadPair {
            name_r1: b"r1",
            seq_r1,
            qual_r1,
            name_r2: b"r2",
            seq_r2,
            qual_r2,
        };
        assert!(p.validate().is_ok());
    }

    #[test]
    fn empty_seq_with_nonempty_qual_rejected() {
        let p = ReadPair {
            name_r1: b"r1",
            seq_r1: b"",
            qual_r1: Some(b"I"),
            name_r2: b"r2",
            seq_r2: b"ACGT",
            qual_r2: None,
        };
        assert!(p.validate().is_err());
    }

    #[test]
    fn qual_length_mismatch_rejected() {
        let p = ReadPair {
            name_r1: b"r1",
            seq_r1: b"ACGT",
            qual_r1: Some(b"!!"),
            name_r2: b"r2",
            seq_r2: b"ACGT",
            qual_r2: None,
        };
        assert!(p.validate().is_err());
    }

    #[test]
    fn single_read_validation() {
        let ok = SingleRead {
            name: b"s",
            seq: b"ACGT",
            qual: Some(b"IIII"),
        };
        assert!(ok.validate().is_ok());
        let bad = SingleRead {
            name: b"s",
            seq: b"ACGT",
            qual: Some(b"II"),
        };
        assert!(bad.validate().is_err());
        let empty = SingleRead {
            name: b"s",
            seq: b"",
            qual: None,
        };
        assert!(empty.validate().is_ok());
        let empty_bad_qual = SingleRead {
            name: b"s",
            seq: b"",
            qual: Some(b"I"),
        };
        assert!(empty_bad_qual.validate().is_err());
    }

    #[test]
    fn record_vec_collects_in_order() {
        let mut v = RecordVec::default();
        v.emit(RecordOrigin::Pair(0), b"ab");
        v.emit(RecordOrigin::Single(3), b"c");
        assert_eq!(
            v.records,
            vec![
                (RecordOrigin::Pair(0), b"ab".to_vec()),
                (RecordOrigin::Single(3), b"c".to_vec())
            ]
        );
    }

    struct Core {
        ref_id: i32,
        pos: i32,
        mapq: u8,
        flag: u16,
        next_ref_id: i32,
        next_pos: i32,
        tlen: i32,
    }

    /// A packed record (`block_size` prefix included) with the given core and
    /// read name `r`. `bin` (4680) and `n_cigar_op` (0) are fixed whatever the
    /// placement: the accessors never read them.
    fn packed(core: &Core) -> Vec<u8> {
        let mut body = Vec::new();
        body.extend_from_slice(&core.ref_id.to_le_bytes());
        body.extend_from_slice(&core.pos.to_le_bytes());
        body.push(2);
        body.push(core.mapq);
        body.extend_from_slice(&4680u16.to_le_bytes());
        body.extend_from_slice(&0u16.to_le_bytes());
        body.extend_from_slice(&core.flag.to_le_bytes());
        body.extend_from_slice(&0u32.to_le_bytes());
        body.extend_from_slice(&core.next_ref_id.to_le_bytes());
        body.extend_from_slice(&core.next_pos.to_le_bytes());
        body.extend_from_slice(&core.tlen.to_le_bytes());
        body.extend_from_slice(b"r\0");
        let mut bytes = u32::try_from(body.len()).unwrap().to_le_bytes().to_vec();
        bytes.extend_from_slice(&body);
        bytes
    }

    fn record(bytes: &[u8]) -> Record<'_> {
        Record { pair_idx: 0, bytes }
    }

    /// Every non-zero field fills all of its bytes, with values that differ in
    /// every byte, so a decoder reading too few bytes or the wrong offset
    /// fails (TLEN is 0 here; the proper-pair test covers it). The mates are
    /// on different references, so the pair is not proper (no
    /// `0x2`) and TLEN is 0, as the spec requires; FLAG `0x841` (paired, first
    /// in pair, supplementary) sets its high byte.
    #[test]
    fn record_accessors_decode_every_byte_of_a_mapped_core() {
        let bytes = packed(&Core {
            ref_id: 0x0102_0304,
            pos: 0x0A0B_0C0D,
            mapq: 60,
            flag: 0x841,
            next_ref_id: 0x0506_0708,
            next_pos: 0x0E0F_1011,
            tlen: 0,
        });
        let r = record(&bytes);
        assert_eq!(r.flags(), 0x841);
        assert_eq!(r.mapping_quality(), Some(60));
        assert_eq!(r.reference_sequence_id(), Some(0x0102_0304));
        assert_eq!(r.alignment_start(), Some(0x0A0B_0C0D));
        assert_eq!(r.mate_reference_sequence_id(), Some(0x0506_0708));
        assert_eq!(r.mate_alignment_start(), Some(0x0E0F_1011));
        assert_eq!(r.template_length(), 0);
    }

    /// A proper pair on one reference: the leftmost read's TLEN is positive,
    /// the rightmost's is its negation, and both fill all four bytes.
    #[test]
    fn record_accessors_decode_a_proper_pair_template_length() {
        let tlen = 0x0123_4567;
        let pos = 0x0A0B_0C0D;
        let mate_pos = pos + tlen - 150;
        for (this, other, flag, expected) in
            [(pos, mate_pos, 0x63, tlen), (mate_pos, pos, 0x93, -tlen)]
        {
            let bytes = packed(&Core {
                ref_id: 0x0102_0304,
                pos: this,
                mapq: 60,
                flag,
                next_ref_id: 0x0102_0304,
                next_pos: other,
                tlen: expected,
            });
            let r = record(&bytes);
            assert_eq!(r.flags(), flag);
            assert_eq!(r.alignment_start(), Some(usize::try_from(this).unwrap()));
            assert_eq!(
                r.mate_alignment_start(),
                Some(usize::try_from(other).unwrap())
            );
            assert_eq!(r.template_length(), expected);
        }
    }

    #[test]
    fn record_accessors_decode_unplaced_core() {
        let bytes = packed(&Core {
            ref_id: -1,
            pos: -1,
            mapq: 255,
            flag: 0x4d,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
        });
        let r = record(&bytes);
        assert_eq!(r.flags(), 0x4d);
        assert_eq!(r.mapping_quality(), None);
        assert_eq!(r.reference_sequence_id(), None);
        assert_eq!(r.alignment_start(), None);
        assert_eq!(r.mate_reference_sequence_id(), None);
        assert_eq!(r.mate_alignment_start(), None);
        assert_eq!(r.template_length(), 0);
    }

    #[test]
    fn record_accessors_keep_zero_mapq() {
        let bytes = packed(&Core {
            ref_id: 0,
            pos: 0,
            mapq: 0,
            flag: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
        });
        let r = record(&bytes);
        assert_eq!(r.mapping_quality(), Some(0));
        assert_eq!(r.reference_sequence_id(), Some(0));
        assert_eq!(r.alignment_start(), Some(0));
    }

    /// `RecordBody` decodes a sink-style body (no prefix). The values fill
    /// every byte and are not meant to form a valid alignment.
    #[test]
    fn record_body_decodes_an_unprefixed_body() {
        let bytes = packed(&Core {
            ref_id: 0x0102_0304,
            pos: 0x0A0B_0C0D,
            mapq: 37,
            flag: 0x0963,
            next_ref_id: -1,
            next_pos: 0x0E0F_1011,
            tlen: -0x0123_4567,
        });
        let b = RecordBody::new(&bytes[4..]);
        assert_eq!(b.flags(), 0x0963);
        assert_eq!(b.mapping_quality(), Some(37));
        assert_eq!(b.reference_sequence_id(), Some(0x0102_0304));
        assert_eq!(b.alignment_start(), Some(0x0A0B_0C0D));
        assert_eq!(b.mate_reference_sequence_id(), None);
        assert_eq!(b.mate_alignment_start(), Some(0x0E0F_1011));
        assert_eq!(b.template_length(), -0x0123_4567);
    }

    /// The documented boundary from both sides: block_size plus the 32-byte
    /// core decodes, one byte less panics. The values are arbitrary, not a
    /// valid alignment.
    #[test]
    fn record_accessors_decode_exactly_block_size_plus_core() {
        let mut bytes = packed(&Core {
            ref_id: 1,
            pos: 2,
            mapq: 3,
            flag: 0x841,
            next_ref_id: 4,
            next_pos: 5,
            tlen: -6,
        });
        bytes.truncate(4 + CORE_LEN);
        bytes[..4].copy_from_slice(&32u32.to_le_bytes());
        let r = record(&bytes);
        assert_eq!(r.flags(), 0x841);
        assert_eq!(r.template_length(), -6);
        let b = RecordBody::new(&bytes[4..]);
        assert_eq!(b.flags(), 0x841);
        assert_eq!(b.template_length(), -6);
    }

    #[test]
    #[should_panic(expected = "shorter than block_size plus its 32-byte core")]
    fn record_accessors_panic_on_truncated_bytes() {
        let _ = record(&[0; 35]).flags();
    }

    /// Any negative id or position is `None`, not only the spec's `-1`.
    #[test]
    fn record_accessors_map_every_negative_placement_to_none() {
        let bytes = packed(&Core {
            ref_id: i32::MIN,
            pos: -2,
            mapq: 0,
            flag: 0x4,
            next_ref_id: -2,
            next_pos: i32::MIN,
            tlen: 0,
        });
        let r = record(&bytes);
        assert_eq!(r.reference_sequence_id(), None);
        assert_eq!(r.alignment_start(), None);
        assert_eq!(r.mate_reference_sequence_id(), None);
        assert_eq!(r.mate_alignment_start(), None);
    }

    /// A `RecordSink` body wrapped in a `Record` has no `block_size` prefix:
    /// its refID is read as one, and the mismatch panics instead of decoding
    /// every field 4 bytes off.
    #[test]
    #[should_panic(expected = "decode it with RecordBody")]
    fn record_accessors_panic_on_a_body_without_block_size() {
        let bytes = packed(&Core {
            ref_id: 0,
            pos: 1_000,
            mapq: 60,
            flag: 0x63,
            next_ref_id: 0,
            next_pos: 1_250,
            tlen: 400,
        });
        // A real body is longer than the core: SEQ, QUAL and tags follow it.
        let mut body = bytes[4..].to_vec();
        body.resize(200, 0);
        let _ = record(&body).flags();
    }

    #[test]
    #[should_panic(expected = "shorter than its 32-byte core")]
    fn record_body_accessors_panic_on_truncated_body() {
        let _ = RecordBody::new(&[0; 31]).template_length();
    }

    #[test]
    fn scratch_is_send_and_regs_is_send() {
        fn assert_send<T: Send>() {}
        assert_send::<AlignScratch>();
        assert_send::<AlnRegs>();
    }
}
