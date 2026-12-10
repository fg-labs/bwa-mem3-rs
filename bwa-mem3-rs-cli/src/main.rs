//! `bwa-rs` CLI — minimal `bwa-mem3 mem`-equivalent wrapper.
//!
//! Reads paired FASTQ(s), aligns via bwa-rs's `align_batch`, writes a
//! BGZF-compressed BAM stream. Output structure is proper BAM: magic +
//! header text + contig table + concatenated packed records + BGZF EOF.

/// Route every allocation through mimalloc — Rust's, and (via the `override`
/// feature) the linked bwa-mem3 C++'s `malloc`/`free`, which otherwise fall to
/// the system allocator and contend its per-thread arenas under multithreaded
/// alignment. Upstream bwa-mem3 links mimalloc by default (`USE_MIMALLOC=1`);
/// this reproduces that `malloc`/`free` interpose only — the other
/// `USE_MIMALLOC`-gated upstream paths (e.g. the huge-page arena reservation in
/// `bwa_hugepages.cpp`) are not compiled in here (`bwa-mem3-sys` never defines
/// `USE_MIMALLOC`) and are unreachable from this CLI regardless.
///
/// `bwa-mem3-sys` stays allocator-neutral; the binary that links it owns this
/// choice, and `MiMalloc` being the global allocator is what pulls mimalloc's
/// (single-object) `malloc` overrides into the link so the C interpose takes
/// effect.
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Write};
use std::path::PathBuf;

use anyhow::{Context, Result};
use bwa_mem3_rs::{align_batch, shm, BwaIndex, MdMode, MemOpts, MethChem, MethContext, ReadPair};
use clap::{Parser, Subcommand, ValueEnum};
use flate2::read::MultiGzDecoder;
use noodles_bgzf as bgzf;

#[derive(Parser, Debug)]
#[command(
    name = "bwa-rs",
    version,
    about = "Thin CLI over bwa-rs: align paired FASTQ to BAM"
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand, Debug)]
enum Cmd {
    /// Align paired-end reads to a reference and emit BAM.
    Mem {
        /// Prefix of a prebuilt bwa-mem3 index (e.g. `ref.fa`).
        prefix: PathBuf,
        /// R1 FASTQ (gz-compressed inputs supported).
        r1: PathBuf,
        /// R2 FASTQ.
        r2: PathBuf,
        /// Output BAM (stdout if omitted).
        #[arg(short = 'o', long)]
        output: Option<PathBuf>,
        /// Pairs per alignment batch.
        #[arg(long, default_value_t = 1024)]
        batch_size: usize,
        /// Minimum seed length (`-k`).
        #[arg(short = 'k', long)]
        min_seed_len: Option<i32>,
        /// Bisulfite (BS-seq) alignment (`--meth[=emseq|taps|5base]`). Requires a
        /// dual index built with `bwa-mem3 index --meth` (with or without
        /// `--meth-only`): `<prefix>` is the original reference and
        /// `<prefix>.meth` the converted seed index.
        /// Emits Bismark `XR`/`XG`/`XM` tags. The chemistry decides which base
        /// `XM` calls methylated and defaults to `emseq`; as with `bwa-mem3`,
        /// give it as `--meth=taps`, not `--meth taps`.
        #[arg(
            long,
            value_name = "CHEM",
            value_enum,
            num_args = 0..=1,
            require_equals = true,
            default_missing_value = "emseq"
        )]
        meth: Option<MethChemArg>,
        /// Where a methylation conversion is free (`--meth-context`): `all`
        /// (every C; the default) or `cpg` (only at a CpG). `cpg` needs
        /// `--meth=taps` or `--meth=5base`, as with `bwa-mem3`.
        #[arg(long, value_name = "CTX", value_enum, requires = "meth")]
        meth_context: Option<MethContextArg>,
        /// How the MD tag is written: `full` (literal; the default), `short`
        /// (only the mismatches NM counts; the same as `full` without
        /// `--meth`) or `none`. Under `--meth`, `short` writes the conversions
        /// the scoring frees as matches, so rebuilding the reference from
        /// CIGAR + SEQ + MD yields the read's base there; keep `full` for
        /// literal reference differences.
        #[arg(long, value_name = "MODE", value_enum, default_value = "full")]
        md: MdModeArg,
    },
    /// Manage indexes pinned in POSIX shared memory.
    Shm {
        #[command(subcommand)]
        action: ShmAction,
    },
}

/// `--meth` chemistry, spelled as `bwa-mem3 mem --meth=...` accepts it.
#[derive(Clone, Copy, Debug, ValueEnum)]
enum MethChemArg {
    /// Bisulfite or EM-seq: unmethylated C converts to T.
    #[value(alias = "em-seq", alias = "bisulfite")]
    Emseq,
    /// TAPS: methylated C converts to T. Illumina 5-base (`5base`, bwa-mem3
    /// v0.16.0+) is the same chemistry as far as the aligner is concerned.
    #[value(alias = "5base", alias = "5-base")]
    Taps,
}

/// `--meth-context`, spelled as `bwa-mem3 mem` accepts it.
#[derive(Clone, Copy, Debug, ValueEnum)]
enum MethContextArg {
    /// A conversion is free at every C.
    All,
    /// A conversion is free only at a CpG.
    Cpg,
}

impl From<MethContextArg> for MethContext {
    fn from(arg: MethContextArg) -> Self {
        match arg {
            MethContextArg::All => MethContext::All,
            MethContextArg::Cpg => MethContext::Cpg,
        }
    }
}

/// `--md`, spelled as `bwa-mem3 mem` accepts it.
#[derive(Clone, Copy, Debug, ValueEnum)]
enum MdModeArg {
    /// The literal MD.
    Full,
    /// Only the mismatches NM counts.
    Short,
    /// No MD tag.
    None,
}

impl From<MdModeArg> for MdMode {
    fn from(arg: MdModeArg) -> Self {
        match arg {
            MdModeArg::Full => MdMode::Full,
            MdModeArg::Short => MdMode::Short,
            MdModeArg::None => MdMode::None,
        }
    }
}

impl From<MethChemArg> for MethChem {
    fn from(arg: MethChemArg) -> Self {
        match arg {
            MethChemArg::Emseq => MethChem::EmSeq,
            MethChemArg::Taps => MethChem::Taps,
        }
    }
}

#[derive(Subcommand, Debug)]
enum ShmAction {
    /// Stage an index into shared memory so subsequent loads attach.
    #[command(alias = "stage")]
    Load {
        /// Prefix of a prebuilt bwa-mem3 index (e.g. `ref.fa`).
        prefix: PathBuf,
    },
    /// List staged indexes (one `<basename>\t<bytes>` line per entry).
    List,
    /// Drop every staged segment.
    Drop,
    /// Print whether `<prefix>` is staged. Exits 0 if staged, 1 if not.
    Status {
        /// Prefix of a prebuilt bwa-mem3 index (e.g. `ref.fa`).
        prefix: PathBuf,
    },
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::Mem {
            prefix,
            r1,
            r2,
            output,
            batch_size,
            min_seed_len,
            meth,
            meth_context,
            md,
        } => run_mem(
            &prefix,
            &r1,
            &r2,
            output.as_deref(),
            batch_size,
            min_seed_len,
            meth.map(MethChem::from),
            meth_context.map(MethContext::from),
            md.into(),
        ),
        Cmd::Shm { action } => run_shm(action),
    }
}

fn run_shm(action: ShmAction) -> Result<()> {
    match action {
        ShmAction::Load { prefix } => shm::stage(&prefix)
            .with_context(|| format!("staging index {prefix:?} in shared memory")),
        ShmAction::List => shm::list().context("listing staged shared-memory segments"),
        ShmAction::Drop => shm::destroy().context("dropping staged shared-memory segments"),
        ShmAction::Status { prefix } => {
            let staged = shm::is_staged(&prefix)
                .with_context(|| format!("probing shm registry for {prefix:?}"))?;
            println!("{}", if staged { "staged" } else { "not staged" });
            std::process::exit(if staged { 0 } else { 1 });
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn run_mem(
    prefix: &std::path::Path,
    r1_path: &std::path::Path,
    r2_path: &std::path::Path,
    output: Option<&std::path::Path>,
    batch_size: usize,
    min_seed_len: Option<i32>,
    meth: Option<MethChem>,
    meth_context: Option<MethContext>,
    md: MdMode,
) -> Result<()> {
    // Options first, as `bwa-mem3 mem` does: an invalid combination (e.g.
    // `--meth-context cpg` with em-seq) fails before a multi-GB index load.
    let mut opts = MemOpts::new()?;
    opts.set_pe(true).set_md_mode(md);
    if let Some(chem) = meth {
        opts.set_meth(true);
        // Before the defaults: TAPS changes the scoring mode they pick, and
        // they validate the context against the chemistry and scoring.
        opts.set_meth_chem(chem);
        if let Some(ctx) = meth_context {
            opts.set_meth_context(ctx);
        }
        // What `bwa-mem3 mem --meth` sets, so `bwa-rs mem --meth` is a drop-in
        // for it: the bwameth-compatibility bundle, the TAPS scoring default,
        // and SPEC30 seed pruning (which changes output). The bundle is
        // bwa-mem3's own `mem_opt_apply_meth_defaults` rather than a copy: it
        // used to be a hand-ported copy and had already drifted, applying
        // bwameth's constants flat where upstream scales each by the match
        // score (see "Defaulted parameters are a silent-breakage surface" in
        // `docs/shim-internals.md`, and `MemOpts::apply_meth_defaults`).
        //
        // `-C` (`copy_comment`) is part of upstream's bundle but is deliberately
        // not mirrored: it lives on `fastmap.cpp`'s local worker struct, not on
        // `mem_opt_t`, and governs only FASTQ comment passthrough, which this
        // crate never populates (`copy_pairs_to_seqs` leaves `bseq1_t::comment`
        // null).
        //
        // Upstream applies each knob only when the user did not pass the
        // corresponding flag; the helper is told nothing was set, which is
        // correct here because `bwa-rs mem` exposes none of them (only `-k`,
        // which is not in the bundle). If any IS added, mind the asymmetry:
        // `-A` must be applied BEFORE this call (the constants scale by it),
        // while `-T`, `-U` and `-L` must be applied AFTER or they are silently
        // overwritten. `-B` is the awkward one: the bundle writes it only under
        // COLLAPSED scoring, so it must come after under COLLAPSED but survives
        // the call under GENOMIC/NEUTRAL.
        opts.apply_meth_defaults()?;
    }
    if let Some(k) = min_seed_len {
        opts.set_min_seed_len(k);
    }

    // In --meth mode the seed index is `<prefix>.meth` and the original
    // reference is `<prefix>` (built together by `bwa-mem3 index --meth`).
    let idx = if meth.is_some() {
        let mut seed = prefix.as_os_str().to_owned();
        seed.push(".meth");
        let seed = std::path::PathBuf::from(seed);
        BwaIndex::load_meth(&seed, prefix)
            .with_context(|| format!("loading meth dual index {seed:?} / {prefix:?}"))?
    } else {
        BwaIndex::load(prefix).with_context(|| format!("loading index {prefix:?}"))?
    };

    let r1 = open_fastq(r1_path)?;
    let r2 = open_fastq(r2_path)?;
    let mut r1_it = noodles_fastq::io::Reader::new(r1);
    let mut r2_it = noodles_fastq::io::Reader::new(r2);

    // Build the header before opening the output, so a header error leaves
    // an existing destination file untouched rather than truncated.
    let header_text = bam_header_text(&idx, &opts)?;
    let out: Box<dyn Write> = match output {
        Some(p) => Box::new(File::create(p).with_context(|| format!("create {p:?}"))?),
        None => Box::new(io::stdout().lock()),
    };
    let mut bgzf_writer = bgzf::io::Writer::new(out);

    write_bam_header(&mut bgzf_writer, &idx, &header_text)?;

    // Buffers: we accumulate full Record structures so lifetime-free
    // ownership is easy. Each inner Vec holds name + seq + qual.
    let mut pending: Vec<PendingPair> = Vec::with_capacity(batch_size);
    let mut total_recs: u64 = 0;

    loop {
        pending.clear();
        for _ in 0..batch_size {
            let mut rec1 = noodles_fastq::Record::default();
            let mut rec2 = noodles_fastq::Record::default();
            let got1 = r1_it.read_record(&mut rec1).context("reading R1")?;
            let got2 = r2_it.read_record(&mut rec2).context("reading R2")?;
            match (got1, got2) {
                (0, 0) => break,
                (0, _) | (_, 0) => anyhow::bail!("R1 and R2 have unequal lengths"),
                _ => {}
            }
            pending.push(PendingPair::from_records(&rec1, &rec2));
        }
        if pending.is_empty() {
            break;
        }

        // Build ReadPair views into the pending Vec.
        let pairs: Vec<ReadPair<'_>> = pending
            .iter()
            .map(|p| ReadPair {
                name_r1: &p.name_r1,
                seq_r1: &p.seq_r1,
                qual_r1: Some(&p.qual_r1),
                name_r2: &p.name_r2,
                seq_r2: &p.seq_r2,
                qual_r2: Some(&p.qual_r2),
            })
            .collect();

        let (aln, _) = align_batch(&idx, &opts, &pairs, None).context("align_batch")?;
        for r in aln.iter() {
            bgzf_writer.write_all(r.bytes).context("writing record")?;
            total_recs += 1;
        }
    }

    bgzf_writer.finish().context("finalizing BGZF stream")?;
    eprintln!("bwa-rs: wrote {total_recs} records");
    Ok(())
}

struct PendingPair {
    name_r1: Vec<u8>,
    seq_r1: Vec<u8>,
    qual_r1: Vec<u8>,
    name_r2: Vec<u8>,
    seq_r2: Vec<u8>,
    qual_r2: Vec<u8>,
}

impl PendingPair {
    fn from_records(r1: &noodles_fastq::Record, r2: &noodles_fastq::Record) -> Self {
        Self {
            name_r1: r1.name().to_vec(),
            seq_r1: r1.sequence().to_vec(),
            qual_r1: r1.quality_scores().to_vec(),
            name_r2: r2.name().to_vec(),
            seq_r2: r2.sequence().to_vec(),
            qual_r2: r2.quality_scores().to_vec(),
        }
    }
}

/// Open a FASTQ file, transparently decompressing `.gz` / `.fq.gz`.
fn open_fastq(path: &std::path::Path) -> Result<Box<dyn BufRead>> {
    let f = File::open(path).with_context(|| format!("open {path:?}"))?;
    let is_gz = path
        .extension()
        .and_then(|s| s.to_str())
        .is_some_and(|s| s.eq_ignore_ascii_case("gz"));
    if is_gz {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(f))))
    } else {
        Ok(Box::new(BufReader::new(f)))
    }
}

/// The SAM header text the BAM carries: `@HD` + `@SQ` lines, then this
/// program's `@PG`.
///
/// # Compat-target coverage
///
/// `compat_target_t` (bwa-mem3 v0.9.0) carries the output-shaping switches;
/// "`compat_target_t` switches" in `docs/shim-internals.md` tabulates each one.
/// This writer honors `emit_hd` / `hd_line` through bwa-mem3's own `bwa_build_sam_hdr`
/// ([`BwaIndex::sam_header`]), which also writes `AH:*` on ALT contigs' `@SQ`;
/// the record emitter honors `emit_mq` and `emit_hn`. `read_sidecar` is
/// **deliberately not implemented**: it makes bwa-mem3 load an optional
/// `<prefix>.hdr` / `<baseprefix>.dict` alongside the index and merge its
/// richer `@SQ` (`M5`/`AS`/`UR`/`SP`) plus any `@CO`/`@RG` into the header
/// (`bwa_load_hdr_from_index`, bwa.cpp:987). That is header *provenance*
/// metadata, not alignment output — every record this crate emits is
/// unaffected — and a partial merge that got lh3/bwa#348's precedence rules
/// subtly wrong would be worse than a header that is honestly minimal. So:
/// with a sidecar present next to the index, this header's `@HD`/`@SQ` can
/// differ from what `bwa-mem3 mem` would write (the CLI takes the sidecar's
/// `@HD` and `@SQ` block, or under `--meth` merges its identity tags into the
/// generated `@SQ`) and it lacks the sidecar's other records. Records still
/// match byte for byte, unless the sidecar lists the contigs in a different
/// order: the CLI's BAM writer then remaps each record's `tid`/`mtid` onto the
/// sidecar's order, while bwa-rs keeps the index's, so the same alignments
/// carry different reference IDs.
fn bam_header_text(idx: &BwaIndex, opts: &MemOpts) -> Result<String> {
    // @HD and @SQ from bwa-mem3's own header builder, so they cannot drift
    // from the CLI's (@HD from the compat target, AH:* on ALT contigs).
    let mut text = idx.sam_header(opts)?;
    text.push_str("@PG\tID:bwa-rs\tPN:bwa-rs\tVN:");
    text.push_str(env!("CARGO_PKG_VERSION"));
    text.push('\n');
    Ok(text)
}

/// Emit the binary BAM header around `text` (from [`bam_header_text`]):
/// [`BwaIndex::bam_header`], whose reference list is the index's contigs in the
/// order records' `tid`/`mtid` index.
fn write_bam_header<W: Write>(w: &mut W, idx: &BwaIndex, text: &str) -> Result<()> {
    w.write_all(&idx.bam_header(text)?)?;
    Ok(())
}

// Silence unused warnings when Read isn't touched directly (noodles handles it).
#[allow(dead_code)]
fn _ensure_read_trait_in_scope<R: Read>(_: R) {}

#[cfg(test)]
mod tests {
    use super::*;
    use bwa_mem3_rs::MethScoring;

    /// As `bwa-mem3 mem` does, any explicit `--meth-context` (even the default
    /// `all`) is refused without `--meth`.
    #[test]
    fn meth_context_requires_meth() {
        for ctx in ["all", "cpg"] {
            let err = Cli::try_parse_from(["bwa-rs", "mem", "p", "a", "b", "--meth-context", ctx])
                .unwrap_err();
            assert_eq!(
                err.kind(),
                clap::error::ErrorKind::MissingRequiredArgument,
                "{ctx}"
            );
        }
        assert!(Cli::try_parse_from([
            "bwa-rs",
            "mem",
            "p",
            "a",
            "b",
            "--meth=taps",
            "--meth-context",
            "cpg"
        ])
        .is_ok());
    }

    /// Pins every knob in the `--meth` bundle against upstream's list in
    /// `mem_opt_apply_meth_defaults` (`bwamem.cpp:504`, called from
    /// `fastmap.cpp:2699`).
    ///
    /// Worth having as a value-by-value assertion rather than relying on the
    /// CLI-parity tests: only `-M` changes output on any fixture we have, so a
    /// wrong `T`, clip penalty, or unpaired penalty would sail through every
    /// other test in the suite. On a vendor refresh, diff that function and
    /// update both it and this test together — find it by name, since the line
    /// numbers move on most refreshes.
    #[test]
    fn meth_defaults_match_upstreams_bwameth_bundle() {
        let mut opts = MemOpts::new().unwrap();
        opts.set_meth(true);
        opts.apply_meth_defaults().unwrap();

        assert_eq!(opts.minimum_score(), 40, "bwameth -T 40");
        assert_eq!(opts.clip_penalty(), (10, 10), "bwameth -L 10,10");
        assert_eq!(opts.unpaired_penalty(), 100, "bwameth -U 100");
        assert!(opts.mark_split_secondary(), "-M");
        assert_eq!(
            opts.meth_scoring().unwrap(),
            MethScoring::Genomic,
            "em-seq --meth scores GENOMIC by default (bwa-mem3 v0.17.0)"
        );
        assert_eq!(
            opts.mismatch_penalty(),
            4,
            "the default GENOMIC scoring (bwa-mem3 v0.17.0) keeps bwa's -B 4; \
             bwameth's -B 2 is COLLAPSED-only"
        );
    }

    /// The regression that motivated calling upstream's helper instead of
    /// replicating the bundle.
    ///
    /// bwameth quotes its constants at bwa's default match score (`a == 1`),
    /// and upstream scales each by `opt->a` — every one of these options is
    /// expressed in units of the match score, and bwa's `update_a()` scales the
    /// non-meth defaults the same way. The hand-ported copy applied them flat,
    /// so `--meth` with a non-default `-A` left `T` at 40 while the alignment
    /// scores it gates had been multiplied.
    ///
    /// `a = 3` rather than 2 on purpose: at `a = 2` the scaled `-B 2` lands on
    /// 4, which is also bwa's default `b`, so the assertion could not tell a
    /// scaled value from an unchanged one.
    #[test]
    fn meth_defaults_scale_with_the_match_score() {
        let mut opts = MemOpts::new().unwrap();
        opts.set_meth(true);
        // COLLAPSED explicitly: it is the one mode that moves `b`, and no
        // longer the default (bwa-mem3 v0.17.0 made GENOMIC the default).
        opts.set_meth_scoring(MethScoring::Collapsed);
        // Before the call: `a` is an input the constants are scaled by.
        opts.set_match_score(3);
        opts.apply_meth_defaults().unwrap();

        assert_eq!(opts.minimum_score(), 120, "bwameth -T 40, scaled by a=3");
        assert_eq!(
            opts.clip_penalty(),
            (30, 30),
            "bwameth -L 10,10, scaled by a=3"
        );
        assert_eq!(
            opts.unpaired_penalty(),
            300,
            "bwameth -U 100, scaled by a=3"
        );
        assert_eq!(
            opts.mismatch_penalty(),
            6,
            "bwameth -B 2 under COLLAPSED, scaled by a=3 (default b is 4, so \
             an unscaled result would read 2 and a stale one 4)"
        );

        // The scalar fields above are not what the Smith-Waterman kernels read
        // — they read the matrices, which the shim rebuilds after applying the
        // bundle precisely because the COLLAPSED branch moves `b`. Assert the
        // rebuild happened, or dropping either refill from
        // `shim_opts_apply_meth_defaults` would leave every assertion above
        // passing while alignments scored with the pre-bundle penalty.
        let mat = opts.scoring_matrix();
        assert_eq!(mat[0], 3, "mat diagonal is +a; a stale matrix would read 1");
        assert_eq!(
            mat[1], -6,
            "mat off-diagonal is -b; unscaled would read -2, stale -4"
        );

        // The meth matrices are copies of `mat` with the conversion cells
        // freed, so it is their ORDINARY off-diagonal that pins the second
        // refill. The conversion and mirror cells are derived from `a` and the
        // scoring mode alone — never from `b` — and `set_match_score` above
        // already filled them, so asserting only those would pass even with
        // `mem_opt_fill_meth_mat` deleted from the shim. Verified by mutation:
        // dropping that call leaves the cells below at the pre-bundle -4.
        let (mat_ot, mat_ob) = opts.meth_scoring_matrices();
        assert_eq!(
            mat_ot[1], -6,
            "mat_ot off-diagonal tracks -b through mem_opt_fill_meth_mat; \
             a stale copy would read -4"
        );
        assert_eq!(mat_ob[1], -6, "mat_ob off-diagonal likewise");

        // The freed cells themselves: +a under COLLAPSED, mirror cell included.
        // Indexed by (ref base, read base) over A,C,G,T,N — the same row-major
        // 5x5 addressing upstream's mem_opt_fill_meth_mat writes.
        const A: usize = 0;
        const C: usize = 1;
        const G: usize = 2;
        const T: usize = 3;
        let cell = |reference: usize, read: usize| reference * 5 + read;
        assert_eq!(mat_ot[cell(C, T)], 3, "OT C->T conversion cell is +a");
        assert_eq!(mat_ob[cell(G, A)], 3, "OB G->A conversion cell is +a");
        assert_eq!(
            mat_ot[cell(T, C)],
            3,
            "COLLAPSED frees the OT mirror cell (ref T / read C) too"
        );
    }

    /// `b` is the one knob the bundle writes *conditionally*, which is what
    /// makes the ordering contract asymmetric even within the "set after"
    /// group: upstream applies bwameth's `-B 2` only under COLLAPSED and leaves
    /// GENOMIC/NEUTRAL on bwa's default, because both are variant-aware and
    /// their mirror cell must stay a real mismatch (`bwamem.cpp:511-515`).
    ///
    /// So a caller-set `-B` *survives* the bundle under GENOMIC and NEUTRAL and
    /// is *overwritten* under COLLAPSED. Pinned here because the ordering docs
    /// on `MemOpts::apply_meth_defaults` and the shim assert exactly this, and
    /// nothing else would catch them drifting back to "always overwritten".
    #[test]
    fn mismatch_penalty_is_overwritten_only_under_collapsed() {
        for scoring in [MethScoring::Genomic, MethScoring::Neutral] {
            let mut opts = MemOpts::new().unwrap();
            opts.set_meth(true);
            opts.set_meth_scoring(scoring);
            opts.set_mismatch_penalty(7);
            opts.apply_meth_defaults().unwrap();
            assert_eq!(
                opts.mismatch_penalty(),
                7,
                "{scoring:?} is variant-aware, so the bundle must leave -B alone"
            );
        }

        // COLLAPSED (no longer the default; see bwa-mem3 v0.17.0) overwrites
        // it with bwameth's 2 * a.
        let mut opts = MemOpts::new().unwrap();
        opts.set_meth(true);
        opts.set_meth_scoring(MethScoring::Collapsed);
        opts.set_mismatch_penalty(7);
        opts.apply_meth_defaults().unwrap();
        assert_eq!(
            opts.mismatch_penalty(),
            2,
            "COLLAPSED applies bwameth's lenient -B 2, clobbering the caller's"
        );
    }

    /// GENOMIC deliberately keeps bwa's `-B 4`; it is the one mode-dependent
    /// knob in the bundle, and the rest must still apply.
    #[test]
    fn genomic_meth_scoring_keeps_the_default_mismatch_penalty() {
        let mut opts = MemOpts::new().unwrap();
        opts.set_meth(true);
        opts.set_meth_scoring(MethScoring::Genomic);
        opts.apply_meth_defaults().unwrap();

        assert_eq!(
            opts.mismatch_penalty(),
            4,
            "GENOMIC is variant-aware and keeps bwa's -B 4"
        );
        assert_eq!(
            opts.minimum_score(),
            40,
            "the rest of the bundle still applies"
        );
        assert!(opts.mark_split_secondary());
    }
}
