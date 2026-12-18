use anyhow::{bail, Context, Result};
use clap::{Args, Parser, Subcommand};
use gcompress::archive::{build_archive, Archive, BuildOptions};
use gcompress::catalog::taxon_matches;
use gcompress::pack::{CodecOptions, SeqCodec, STREAM_NAMES};
use gcompress::plan::{check_inputs, plan_packs, read_genomes_tsv, read_order, PlanOptions};
use std::collections::BTreeMap;
use std::io::{BufRead, BufReader, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

#[derive(Parser)]
#[command(name = "gcompress", version, about = "Compressed, taxonomy-aware archives of genome assemblies")]
struct Cli {
    /// Worker threads (default: all cores)
    #[arg(short = 't', long, global = true)]
    threads: Option<usize>,
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Build an archive from a genome table
    Build(BuildArgs),
    /// Extract genomes (all, by taxon, or by accession)
    Extract(ExtractArgs),
    /// List genomes in an archive
    List(ListArgs),
    /// Count genomes per taxon at a rank
    Taxa(TaxaArgs),
    /// Show archive statistics
    Stats(StatsArgs),
    /// Decode every genome and check MD5s against the catalogue
    Verify(VerifyArgs),
    /// Add genomes to an archive in place, e.g. to update it to a new GTDB release
    Append(AppendArgs),
    /// Remove the unfinished tail an interrupted `append` left behind
    Repair(RepairArgs),
    /// Order genomes within each species by MinHash similarity (for `build --order`)
    Order(OrderArgs),
    /// Benchmark the sequence codec on a list of FASTA files (development)
    #[command(hide = true)]
    CodecBench(CodecBenchArgs),
}

#[derive(Args)]
struct RepairArgs {
    archive: PathBuf,
}

#[derive(Args)]
struct AppendArgs {
    archive: PathBuf,
    /// TSV: accession, FASTA path, GTDB taxonomy[, genome size bp]. Genomes not yet in the
    /// archive are added; genomes already in it take this taxonomy.
    #[arg(short, long)]
    genomes: PathBuf,
    /// Also drop archive genomes that are not in --genomes (catalogue only; space is kept)
    #[arg(long)]
    prune: bool,
    /// File with accessions to drop
    #[arg(long)]
    remove: Option<PathBuf>,
    /// Optional genome order for the new genomes (see `order`)
    #[arg(long)]
    order: Option<PathBuf>,
    #[arg(long, default_value_t = 200_000_000)]
    min_pack_bases: u64,
    #[arg(long, default_value_t = 2_000_000_000)]
    max_pack_bases: u64,
    #[arg(long, default_value_t = 0)]
    anchors: usize,
    /// Do not let new packs reference existing packs (larger, but every pack stays independent)
    #[arg(long)]
    no_reference: bool,
    /// Decode each new pack right after encoding it and check every genome against its input
    #[arg(long)]
    verify: bool,
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Args)]
struct OrderArgs {
    /// TSV: accession, FASTA path (.gz ok), GTDB taxonomy[, genome size bp]
    #[arg(short, long)]
    genomes: PathBuf,
    /// Output: one accession per line
    #[arg(short, long)]
    output: PathBuf,
    /// Species with fewer genomes keep accession order (and are not read)
    #[arg(long, default_value_t = 3)]
    min_species: usize,
    /// Only order species with at least this many bases (e.g. the build's --max-pack-bases:
    /// species that fit in one pack gain little from ordering)
    #[arg(long, default_value_t = 0)]
    min_species_bases: u64,
    /// Newick trees (GTDB bac120/ar53, .gz ok): species are written in leaf order of their
    /// genomes; species with no genome in a tree follow in taxonomy order
    #[arg(long)]
    tree: Vec<PathBuf>,
    /// k-mer length (1-31)
    #[arg(short, long, default_value_t = 21, value_parser = clap::value_parser!(u32).range(1..=31))]
    k: u32,
    /// MinHash sketch size (at least 1)
    #[arg(long, default_value_t = 1000, value_parser = at_least::<1>)]
    sketch: usize,
    /// Exact UPGMA up to this many genomes (at least 2); larger species are bisected first
    #[arg(long, default_value_t = 1500, value_parser = at_least::<2>)]
    leaf_max: usize,
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Args)]
struct CodecBenchArgs {
    /// File with one FASTA path per line (order = compression order)
    list: PathBuf,
    /// gseq or zstd
    #[arg(long, default_value = "gseq")]
    codec: String,
    #[arg(long, default_value_t = 20)]
    k: u32,
    /// Spaced seed (every third position ignored; k % 3 == 2)
    #[arg(long, default_value_t = true, action = clap::ArgAction::Set)]
    spaced: bool,
    #[arg(long, default_value_t = 8)]
    step: u32,
    #[arg(long, default_value_t = 8)]
    slots: usize,
    #[arg(long, default_value_t = 24)]
    min_match: u32,
    #[arg(long, default_value_t = 12)]
    min_rep: u32,
    #[arg(long, default_value_t = 12)]
    min_near: u32,
    #[arg(long, default_value_t = 64)]
    rep_good: u32,
    #[arg(long, default_value_t = 0)]
    rep_bonus: u32,
    #[arg(long, default_value_t = 44)]
    jump_min: u32,
    #[arg(long, default_value_t = 8)]
    jump_margin: u32,
    #[arg(long, default_value_t = 12)]
    jump_poor: u32,
    #[arg(long, default_value_t = 8)]
    lit_lo: u32,
    #[arg(long, default_value_t = 12)]
    lit_hi: u32,
    #[arg(long, default_value_t = 18)]
    lit_hi_bits: u32,
    /// Anchor mode: first N genomes are anchors; time single-genome decodes too
    #[arg(long, default_value_t = 0)]
    anchors: usize,
    /// zstd level (zstd codec)
    #[arg(long, default_value_t = 15)]
    level: i32,
}

#[derive(Args)]
struct BuildArgs {
    /// TSV: accession, FASTA path (.gz ok), GTDB taxonomy[, genome size bp]
    #[arg(short, long)]
    genomes: PathBuf,
    /// Output archive
    #[arg(short, long)]
    output: PathBuf,
    /// Optional genome order (one accession per line), applied within species
    #[arg(long)]
    order: Option<PathBuf>,
    /// Pool species smaller than this many bases with taxonomic neighbours
    #[arg(long, default_value_t = 200_000_000)]
    min_pack_bases: u64,
    /// Split packs larger than this many bases
    #[arg(long, default_value_t = 2_000_000_000)]
    max_pack_bases: u64,
    /// Sequence codec: gseq (reference matching + context mixing) or zstd (fast, larger)
    #[arg(long, default_value = "gseq", value_parser = ["gseq", "zstd"])]
    seq_codec: String,
    /// gseq anchor mode: genomes after the first N of each pack reference only those N anchors
    /// and themselves, so a single genome decodes without the rest of its pack (0 = off)
    #[arg(long, default_value_t = 0)]
    anchors: usize,
    /// zstd level for sequence data (zstd codec)
    #[arg(long, default_value_t = 15)]
    level: i32,
    /// Maximum zstd window log for sequence data (zstd codec)
    #[arg(long, default_value_t = 30)]
    window_log: u32,
    /// Only print the packing plan
    #[arg(long)]
    dry_run: bool,
    /// Decode each pack right after encoding it and check every genome against its input
    #[arg(long)]
    verify: bool,
    /// Replace the output archive if it already exists
    #[arg(short, long)]
    force: bool,
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Args)]
struct Selection {
    /// Select every genome
    #[arg(long)]
    all: bool,
    /// Select genomes in a taxon, e.g. "g__Escherichia" or a ';'-separated prefix (repeatable)
    #[arg(long)]
    taxon: Vec<String>,
    /// Select a genome by accession (repeatable)
    #[arg(long)]
    genome: Vec<String>,
    /// File with one accession per line
    #[arg(long)]
    list: Option<PathBuf>,
}

#[derive(Args)]
struct ExtractArgs {
    archive: PathBuf,
    #[command(flatten)]
    sel: Selection,
    /// Write one <accession>.fna[.gz] per genome into this directory
    #[arg(short = 'O', long, conflicts_with = "stdout")]
    outdir: Option<PathBuf>,
    /// Write all selected genomes, concatenated, to stdout
    #[arg(short = 'c', long)]
    stdout: bool,
    /// gzip the output at this level (1-9); with --stdout, one gzip member per genome
    #[arg(long, value_parser = clap::value_parser!(u32).range(1..=9))]
    gzip: Option<u32>,
    /// Check MD5 of every extracted genome
    #[arg(long)]
    verify: bool,
    /// Decode but discard output (throughput test)
    #[arg(long)]
    null: bool,
}

#[derive(Args)]
struct ListArgs {
    archive: PathBuf,
    #[command(flatten)]
    sel: Selection,
    /// Also print pack, size, records and taxonomy
    #[arg(short, long)]
    long: bool,
}

#[derive(Args)]
struct TaxaArgs {
    archive: PathBuf,
    /// Rank prefix: d, p, c, o, f, g or s
    #[arg(short, long, default_value = "s")]
    rank: String,
}

#[derive(Args)]
struct StatsArgs {
    archive: PathBuf,
    /// Print the pack table instead: id, genomes, FASTA bytes, archive bytes, reference pack
    #[arg(long)]
    packs: bool,
}

#[derive(Args)]
struct VerifyArgs {
    archive: PathBuf,
}

/// clap parser for a count with a lower bound.
fn at_least<const MIN: usize>(s: &str) -> std::result::Result<usize, String> {
    match s.parse::<usize>() {
        Ok(v) if v >= MIN => Ok(v),
        Ok(_) => Err(format!("must be at least {MIN}")),
        Err(e) => Err(e.to_string()),
    }
}

fn main() {
    if let Err(e) = run() {
        // A closed pipe (e.g. `gcompress extract ... -c | head`) is not an error.
        let broken_pipe = e
            .chain()
            .any(|c| c.downcast_ref::<std::io::Error>().is_some_and(|io| io.kind() == std::io::ErrorKind::BrokenPipe));
        if broken_pipe {
            std::process::exit(0);
        }
        eprintln!("Error: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let cli = Cli::parse();
    if let Some(t) = cli.threads {
        rayon::ThreadPoolBuilder::new().num_threads(t).build_global()?;
    }
    match cli.cmd {
        Cmd::Build(a) => cmd_build(a),
        Cmd::Extract(a) => cmd_extract(a),
        Cmd::List(a) => cmd_list(a),
        Cmd::Taxa(a) => cmd_taxa(a),
        Cmd::Stats(a) => cmd_stats(a),
        Cmd::Verify(a) => cmd_verify(a),
        Cmd::Append(a) => cmd_append(a),
        Cmd::Repair(a) => cmd_repair(a),
        Cmd::Order(a) => cmd_order(a),
        Cmd::CodecBench(a) => cmd_codec_bench(a),
    }
}

fn cmd_build(a: BuildArgs) -> Result<()> {
    let t0 = Instant::now();
    let genomes = read_genomes_tsv(&a.genomes)?;
    let order = a.order.as_ref().map(|p| read_order(p)).transpose()?;
    let popts = PlanOptions { min_pack_bases: a.min_pack_bases, max_pack_bases: a.max_pack_bases };
    let packs = plan_packs(&genomes, order.as_ref(), &popts);
    let est: u64 = genomes.iter().map(|g| g.est_bases).sum();
    eprintln!(
        "[build] {} genomes (~{:.2} Gbp) in {} packs (min {} / max {} bases)",
        genomes.len(),
        est as f64 / 1e9,
        packs.len(),
        a.min_pack_bases,
        a.max_pack_bases
    );
    if a.dry_run {
        let mut out = std::io::stdout().lock();
        for (i, p) in packs.iter().enumerate() {
            let b: u64 = p.iter().map(|&g| genomes[g].est_bases).sum();
            let first = &genomes[p[0]].taxonomy;
            let last = &genomes[*p.last().unwrap()].taxonomy;
            writeln!(out, "{i}\t{}\t{b}\t{}\t{}", p.len(), first.rsplit(';').next().unwrap_or(""), last.rsplit(';').next().unwrap_or(""))?;
        }
        return Ok(());
    }
    if a.output.exists() && !a.force {
        bail!("{} already exists; use --force to replace it", a.output.display());
    }
    check_inputs(&genomes)?;
    let seq_codec = if a.seq_codec == "zstd" { SeqCodec::Zstd } else { SeqCodec::Gseq };
    let codec = CodecOptions { seq_level: a.level, max_window_log: a.window_log, seq_codec, anchors: a.anchors, ..Default::default() };
    let seq_desc = match seq_codec {
        SeqCodec::Zstd => format!("zstd level={} window_log={} ldm={}", codec.seq_level, codec.max_window_log, codec.long_distance),
        SeqCodec::Gseq => format!("gseq anchors={} {:?}", codec.anchors, codec.gseq),
    };
    let params = format!(
        "min_pack_bases={} max_pack_bases={} seq_codec={} order={}",
        a.min_pack_bases,
        a.max_pack_bases,
        seq_desc,
        a.order.as_ref().map(|p| p.display().to_string()).unwrap_or_else(|| "taxonomy+accession".into())
    );
    let s = build_archive(&genomes, &packs, &a.output, &BuildOptions { codec, params, verbose: !a.quiet, verify: a.verify })?;
    let el = t0.elapsed().as_secs_f64();
    eprintln!(
        "[build] done: {} genomes, {} packs, {:.3} GB -> {:.3} GB ({:.1}x) in {:.1} s; {} genomes stored verbatim",
        s.n_genomes,
        s.n_packs,
        s.raw_bytes as f64 / 1e9,
        s.archive_bytes as f64 / 1e9,
        s.raw_bytes as f64 / s.archive_bytes as f64,
        el,
        s.raw_mode_genomes
    );
    for (i, name) in STREAM_NAMES.iter().enumerate() {
        eprintln!("[build]   stream {:4}: {:>15} -> {:>13} bytes", name, s.stream_raw[i], s.stream_comp[i]);
    }
    Ok(())
}

/// Returns selected genome ids and the number of requested accessions not found.
fn select(ar: &Archive, sel: &Selection, default_all: bool) -> Result<(Vec<u32>, usize)> {
    let any = sel.all || !sel.taxon.is_empty() || !sel.genome.is_empty() || sel.list.is_some();
    if sel.all || (!any && default_all) {
        return Ok(((0..ar.catalog.genomes.len() as u32).collect(), 0));
    }
    if !any {
        bail!("nothing selected: use --all, --taxon, --genome or --list");
    }
    let mut ids = Vec::new();
    for t in &sel.taxon {
        let v = ar.catalog.genomes_in_taxon(t);
        if v.is_empty() {
            eprintln!("warning: no genomes in taxon '{t}'");
        }
        ids.extend(v);
    }
    let mut accs: Vec<String> = sel.genome.clone();
    if let Some(p) = &sel.list {
        let f = std::fs::File::open(p).with_context(|| format!("opening {}", p.display()))?;
        for line in BufReader::new(f).lines() {
            let line = line?;
            if let Some(a) = line.split('\t').next() {
                if !a.trim().is_empty() {
                    accs.push(a.trim().to_string());
                }
            }
        }
    }
    let (found, missing) = ar.resolve_accessions(accs.iter().map(|s| s.as_str()));
    for m in &missing {
        eprintln!("warning: accession not in archive: {m}");
    }
    ids.extend(found);
    ids.sort_unstable();
    ids.dedup();
    Ok((ids, missing.len()))
}

fn cmd_extract(a: ExtractArgs) -> Result<()> {
    let t0 = Instant::now();
    let ar = Archive::open(&a.archive)?;
    let (ids, n_missing) = select(&ar, &a.sel, false)?;
    if a.outdir.is_none() && !a.stdout && !a.null {
        bail!("choose an output: -O <dir>, --stdout or --null");
    }
    if let Some(d) = &a.outdir {
        std::fs::create_dir_all(d)?;
    }
    if a.outdir.is_some() {
        // accessions become file names: refuse any that would leave the output directory
        for &id in &ids {
            gcompress::catalog::check_accession(&ar.catalog.genomes[id as usize].accession)?;
        }
    }
    let bytes = AtomicU64::new(0);
    // stdout has one writer thread fed through a bounded queue, so decoding threads hand over
    // whole genomes instead of queueing on a lock around the pipe
    let (tx, rx) = std::sync::mpsc::sync_channel::<Vec<u8>>(64);
    let (decoded, written) = std::thread::scope(|s| {
        let writer = s.spawn(move || -> std::io::Result<()> {
            let mut out = std::io::stdout().lock();
            for buf in rx {
                out.write_all(&buf)?;
            }
            out.flush()
        });
        let decoded = ar.par_for_each(&ids, a.verify, |g, data| {
            bytes.fetch_add(data.len() as u64, Ordering::Relaxed);
            if a.null {
                return Ok(());
            }
            if a.stdout {
                let out = match a.gzip {
                    Some(level) => {
                        let mut e = flate2::write::GzEncoder::new(Vec::with_capacity(data.len() / 3), flate2::Compression::new(level));
                        e.write_all(data)?;
                        e.finish()?
                    }
                    None => std::mem::take(data),
                };
                return tx.send(out).map_err(|_| anyhow::anyhow!("stdout closed"));
            }
            let dir = a.outdir.as_ref().unwrap();
            match a.gzip {
                Some(level) => {
                    let f = std::fs::File::create(dir.join(format!("{}.fna.gz", g.accession)))?;
                    let mut e = flate2::write::GzEncoder::new(std::io::BufWriter::new(f), flate2::Compression::new(level));
                    e.write_all(data)?;
                    e.finish()?.flush()?;
                }
                None => std::fs::write(dir.join(format!("{}.fna", g.accession)), &data[..])?,
            }
            Ok(())
        });
        drop(tx);
        (decoded, writer.join().expect("stdout writer panicked"))
    });
    // a failed write is the cause; the decoders only saw the queue close
    written.context("writing to stdout")?;
    decoded?;
    let el = t0.elapsed().as_secs_f64();
    let b = bytes.load(Ordering::Relaxed);
    eprintln!("[extract] {} genomes, {:.3} GB in {:.2} s ({:.0} MB/s)", ids.len(), b as f64 / 1e9, el, b as f64 / 1e6 / el);
    if n_missing > 0 {
        bail!("{n_missing} requested accession(s) not found in archive");
    }
    Ok(())
}

fn cmd_list(a: ListArgs) -> Result<()> {
    let ar = Archive::open(&a.archive)?;
    let (ids, n_missing) = select(&ar, &a.sel, true)?;
    if n_missing > 0 {
        bail!("{n_missing} requested accession(s) not found in archive");
    }
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    for id in ids {
        let g = &ar.catalog.genomes[id as usize];
        if a.long {
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}",
                g.accession, g.pack, g.raw_size, g.n_records, g.seq_len, ar.catalog.taxa[g.taxon as usize]
            )?;
        } else {
            writeln!(out, "{}", g.accession)?;
        }
    }
    Ok(())
}

fn cmd_taxa(a: TaxaArgs) -> Result<()> {
    let ar = Archive::open(&a.archive)?;
    let prefix = format!("{}__", a.rank.trim_end_matches('_'));
    let mut counts: BTreeMap<&str, (usize, std::collections::BTreeSet<u32>)> = BTreeMap::new();
    for g in &ar.catalog.genomes {
        let t = &ar.catalog.taxa[g.taxon as usize];
        if let Some(r) = t.split(';').find(|r| r.starts_with(&prefix)) {
            let e = counts.entry(r).or_default();
            e.0 += 1;
            e.1.insert(g.pack);
        }
    }
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    writeln!(out, "taxon\tgenomes\tpacks")?;
    for (t, (n, p)) in counts {
        debug_assert!(ar.catalog.taxa.iter().any(|x| taxon_matches(x, t)));
        writeln!(out, "{t}\t{n}\t{}", p.len())?;
    }
    Ok(())
}

fn cmd_stats(a: StatsArgs) -> Result<()> {
    let ar = Archive::open(&a.archive)?;
    let c = &ar.catalog;
    if a.packs {
        let mut out = std::io::BufWriter::new(std::io::stdout().lock());
        writeln!(out, "pack\tgenomes\tfasta_bytes\tarchive_bytes\tref_pack")?;
        for (i, p) in c.packs.iter().enumerate() {
            let r = p.ref_pack.map(|r| r.to_string()).unwrap_or_else(|| "-".into());
            writeln!(out, "{i}\t{}\t{}\t{}\t{r}", p.n_genomes, p.raw_bytes, p.len)?;
        }
        return Ok(());
    }
    let raw: u64 = c.genomes.iter().map(|g| g.raw_size).sum();
    let bases: u64 = c.genomes.iter().map(|g| g.seq_len).sum();
    let mut sraw = [0u64; STREAM_NAMES.len()];
    let mut scomp = [0u64; STREAM_NAMES.len()];
    for p in 0..c.packs.len() {
        let h = ar.read_pack_header(p as u32)?;
        for (i, s) in h.streams.iter().enumerate() {
            sraw[i] += s.raw_len;
            scomp[i] += s.comp_len;
        }
    }
    println!("archive\t{}", a.archive.display());
    println!("tool\t{}", c.tool_version);
    println!("params\t{}", c.params);
    println!("genomes\t{}", c.genomes.len());
    println!("genomes_verbatim\t{}", c.genomes.iter().filter(|g| g.raw_mode).count());
    println!("taxa\t{}", c.taxa.len());
    println!("packs\t{}", c.packs.len());
    println!("fasta_bytes\t{raw}");
    println!("sequence_bases\t{bases}");
    println!("archive_bytes\t{}", ar.file_len);
    println!("ratio\t{:.2}", raw as f64 / ar.file_len as f64);
    println!("bits_per_base\t{:.4}", ar.file_len as f64 * 8.0 / bases.max(1) as f64);
    println!("bytes_per_genome\t{:.0}", ar.file_len as f64 / c.genomes.len().max(1) as f64);
    for i in 0..STREAM_NAMES.len() {
        println!("stream_{}\t{}\t{}", STREAM_NAMES[i], sraw[i], scomp[i]);
    }
    Ok(())
}

fn cmd_verify(a: VerifyArgs) -> Result<()> {
    let t0 = Instant::now();
    let ar = Archive::open(&a.archive)?;
    let ids: Vec<u32> = (0..ar.catalog.genomes.len() as u32).collect();
    let bytes = AtomicU64::new(0);
    ar.par_for_each(&ids, true, |_, d| {
        bytes.fetch_add(d.len() as u64, Ordering::Relaxed);
        Ok(())
    })?;
    let el = t0.elapsed().as_secs_f64();
    let b = bytes.load(Ordering::Relaxed);
    eprintln!("[verify] OK: {} genomes, {:.3} GB in {:.2} s ({:.0} MB/s)", ids.len(), b as f64 / 1e9, el, b as f64 / 1e6 / el);
    Ok(())
}

fn cmd_codec_bench(a: CodecBenchArgs) -> Result<()> {
    use gcompress::archive::read_genome_file;
    use gcompress::gseq::{self, MatchParams};
    use rayon::prelude::*;
    let paths: Vec<String> = std::fs::read_to_string(&a.list)?
        .lines()
        .map(|l| l.trim().to_string())
        .filter(|l| !l.is_empty())
        .collect();
    let t0 = Instant::now();
    let parts: Vec<(Vec<u8>, Vec<u8>)> = paths
        .par_iter()
        .map(|p| -> Result<(Vec<u8>, Vec<u8>)> {
            let d = read_genome_file(p)?;
            let parsed = gcompress::fasta::parse_checked(&d);
            let mut h = Vec::new();
            for x in &parsed.headers {
                h.extend_from_slice(x);
                h.push(b'\n');
            }
            Ok((parsed.seq, h))
        })
        .collect::<Result<_>>()?;
    let mut res = Vec::with_capacity(parts.iter().map(|p| p.0.len()).sum());
    let mut hdrs = Vec::new();
    let mut glens = Vec::with_capacity(parts.len());
    for (s, h) in parts {
        res.extend_from_slice(&s);
        hdrs.extend_from_slice(&h);
        glens.push(s.len() as u64);
    }
    let hdr = hdrs.len();
    let hdr_z = zstd::bulk::compress(&hdrs, 19)?.len();
    eprintln!("[bench] {} files, {} residues, {} header bytes, read in {:.1} s", paths.len(), res.len(), hdr, t0.elapsed().as_secs_f64());
    let n = res.len() as f64;
    let t1 = Instant::now();
    let (enc, stats) = if a.codec == "zstd" {
        let mut c = zstd::bulk::Compressor::new(a.level)?;
        c.set_parameter(zstd::zstd_safe::CParameter::EnableLongDistanceMatching(true))?;
        c.set_parameter(zstd::zstd_safe::CParameter::WindowLog(30))?;
        (c.compress(&res)?, None)
    } else {
        let p = MatchParams {
            k: a.k,
            spaced: a.spaced,
            step: a.step,
            slots: a.slots,
            min_match: a.min_match,
            min_rep: a.min_rep,
            min_near: a.min_near,
            rep_good: a.rep_good,
            rep_bonus: a.rep_bonus,
            jump_min: a.jump_min,
            jump_margin: a.jump_margin,
            jump_poor: a.jump_poor,
            lit: gseq::LitParams { lo: a.lit_lo, hi: a.lit_hi, hi_bits: a.lit_hi_bits },
            track_cost: true,
        };
        let (e, s) = gseq::encode_owned(res.clone(), &p, &glens, a.anchors)?;
        (e, Some(s))
    };
    let te = t1.elapsed().as_secs_f64();
    let t2 = Instant::now();
    let dec = if a.codec == "zstd" {
        let mut d = zstd::bulk::Decompressor::new()?;
        d.set_parameter(zstd::zstd_safe::DParameter::WindowLogMax(31))?;
        d.decompress(&enc, res.len())?
    } else {
        gseq::decode(&enc, res.len())?
    };
    let td = t2.elapsed().as_secs_f64();
    if dec != res {
        bail!("ROUNDTRIP MISMATCH");
    }
    if a.codec != "zstd" && glens.len() > 1 {
        // single-genome decode latency: middle and last genome
        let gs = gseq::GseqStream::open(&enc, res.len())?;
        for gi in [glens.len() / 2, glens.len() - 1] {
            let off: u64 = glens[..gi].iter().sum();
            let t = Instant::now();
            let r = gs.decode_ranges(&[(off as usize, (off + glens[gi]) as usize)])?;
            if r[0] != res[off as usize..(off + glens[gi]) as usize] {
                bail!("RANGE MISMATCH genome {gi}");
            }
            println!("  single genome {gi}/{}: {:.3} s", glens.len(), t.elapsed().as_secs_f64());
        }
    }
    println!(
        "codec={} bytes={} hdr_bytes={} bpb={:.4} enc_s={:.2} ({:.1} MB/s) dec_s={:.2} ({:.1} MB/s) per_genome_KB={:.1}",
        a.codec,
        enc.len(),
        hdr_z,
        enc.len() as f64 * 8.0 / n,
        te,
        n / 1e6 / te,
        td,
        n / 1e6 / td,
        enc.len() as f64 / 1e3 / paths.len() as f64
    );
    if let Some(s) = stats {
        let p = &s.parse;
        println!(
            "  exc_bytes={} coder_bytes={} literals={} ({:.2}%) matches={} rep={} near={} jumps={} rc={} matched={} avg_match={:.0}",
            s.exc_bytes,
            s.coder_bytes,
            p.literals,
            100.0 * p.literals as f64 / s.n_symbols.max(1) as f64,
            p.matches,
            p.rep_matches,
            p.near_matches,
            p.jumps,
            p.rc_matches,
            p.matched_bases,
            p.matched_bases as f64 / p.matches.max(1) as f64
        );
        let parts: Vec<String> = gseq::COST_NAMES
            .iter()
            .zip(s.cost.iter())
            .filter(|(_, &c)| c > 0.0)
            .map(|(n, &c)| format!("{n}={:.0}KB", c / 8e3))
            .collect();
        println!("  cost: {}", parts.join(" "));
    }
    Ok(())
}

fn cmd_order(a: OrderArgs) -> Result<()> {
    use gcompress::order::{order_groups, sketch_fasta, OrderParams};
    use rayon::prelude::*;
    use std::collections::BTreeMap;
    use std::sync::atomic::{AtomicU64, Ordering as AO};
    let t0 = Instant::now();
    let genomes = gcompress::plan::read_genomes_tsv(&a.genomes)?;
    let p = OrderParams { k: a.k, sketch: a.sketch, leaf_max: a.leaf_max };
    // species = taxonomy string (its last rank identifies it, but keep the full lineage)
    let mut by_species: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for (i, g) in genomes.iter().enumerate() {
        by_species.entry(g.taxonomy.as_str()).or_default().push(i);
    }
    for v in by_species.values_mut() {
        v.sort_by(|&x, &y| genomes[x].accession.cmp(&genomes[y].accession));
    }
    let big = |v: &Vec<usize>| v.len() >= a.min_species && v.iter().map(|&i| genomes[i].est_bases).sum::<u64>() >= a.min_species_bases;
    let need: Vec<usize> = by_species.values().filter(|v| big(v)).flatten().copied().collect();
    if !a.quiet {
        eprintln!("[order] {} genomes, {} species; sketching {} genomes in species with >= {}", genomes.len(), by_species.len(), need.len(), a.min_species);
    }
    let done = AtomicU64::new(0);
    let bytes = AtomicU64::new(0);
    let sk_list: Vec<(usize, Vec<u64>)> = need
        .par_iter()
        .map(|&i| -> Result<(usize, Vec<u64>)> {
            let d = gcompress::archive::read_genome_file(&genomes[i].path)?;
            let s = sketch_fasta(&d, &p);
            let n = done.fetch_add(1, AO::Relaxed) + 1;
            let b = bytes.fetch_add(d.len() as u64, AO::Relaxed) + d.len() as u64;
            if !a.quiet && n.is_multiple_of(20000) {
                let el = t0.elapsed().as_secs_f64();
                eprintln!("[order] sketched {n}/{} ({:.1} Gbp, {:.0} MB/s, {:.0} s)", need.len(), b as f64 / 1e9, b as f64 / 1e6 / el, el);
            }
            Ok((i, s))
        })
        .collect::<Result<_>>()?;
    let mut sk: Vec<Vec<u64>> = vec![Vec::new(); genomes.len()];
    for (i, s) in sk_list {
        sk[i] = s;
    }
    let t1 = Instant::now();
    // species not selected keep accession order (their sketches were not computed)
    let selected: Vec<Vec<usize>> = by_species.values().filter(|v| big(v)).cloned().collect();
    let mut ordered_sel = order_groups(&selected, &sk, &p)?.into_iter();
    let ordered: Vec<Vec<usize>> = by_species.values().map(|v| if big(v) { ordered_sel.next().unwrap() } else { v.clone() }).collect();
    // species order: tree leaf order of their first genome in a tree, then taxonomy
    let mut leaf_rank: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    for t in &a.tree {
        let d = gcompress::archive::read_genome_file(&t.to_string_lossy())?;
        for l in gcompress::order::newick_leaves(&d) {
            let n = leaf_rank.len();
            leaf_rank.entry(l).or_insert(n);
        }
    }
    let mut sp: Vec<(usize, usize)> = ordered
        .iter()
        .enumerate()
        .map(|(k, g)| (g.iter().filter_map(|&i| leaf_rank.get(&genomes[i].accession).copied()).min().unwrap_or(usize::MAX), k))
        .collect();
    sp.sort();
    if !a.quiet && !a.tree.is_empty() {
        let placed = sp.iter().filter(|x| x.0 != usize::MAX).count();
        eprintln!("[order] {} tree leaves; {placed}/{} species placed by tree", leaf_rank.len(), sp.len());
    }
    let mut out = std::io::BufWriter::new(std::fs::File::create(&a.output)?);
    for g in sp.iter().map(|&(_, k)| &ordered[k]) {
        for &i in g {
            writeln!(out, "{}", genomes[i].accession)?;
        }
    }
    out.flush()?;
    if !a.quiet {
        eprintln!(
            "[order] wrote {} ({} genomes); sketching {:.0} s, ordering {:.0} s",
            a.output.display(),
            genomes.len(),
            t1.duration_since(t0).as_secs_f64(),
            t1.elapsed().as_secs_f64()
        );
    }
    Ok(())
}

fn cmd_repair(a: RepairArgs) -> Result<()> {
    match gcompress::archive::repair_archive(&a.archive)? {
        0 => eprintln!("[repair] {}: nothing to remove", a.archive.display()),
        n => eprintln!("[repair] {}: removed {n} bytes left by an interrupted append", a.archive.display()),
    }
    Ok(())
}

fn cmd_append(a: AppendArgs) -> Result<()> {
    use gcompress::archive::{append_archive, AppendOptions, Archive};
    use std::collections::{HashMap, HashSet};
    let t0 = Instant::now();
    let all = read_genomes_tsv(&a.genomes)?;
    let ar = Archive::open(&a.archive)?;
    let retaxonomy: HashMap<String, String> =
        all.iter().map(|g| (gcompress::catalog::normalize_accession(&g.accession).to_string(), g.taxonomy.clone())).collect();
    let mut remove: Vec<String> = Vec::new();
    if a.prune {
        remove.extend(ar.catalog.genomes.iter().filter(|g| !retaxonomy.contains_key(&g.accession)).map(|g| g.accession.clone()));
    }
    if let Some(p) = &a.remove {
        remove.extend(std::fs::read_to_string(p)?.lines().map(|l| l.trim().to_string()).filter(|l| !l.is_empty() && !l.starts_with('#')));
    }
    let removed: HashSet<&str> = remove.iter().map(|r| gcompress::catalog::normalize_accession(r)).collect();
    let (fresh, skipped) = ar.new_genomes(all);
    let fresh: Vec<_> = fresh.into_iter().filter(|g| !removed.contains(gcompress::catalog::normalize_accession(&g.accession))).collect();
    drop(ar);
    let order = a.order.as_ref().map(|p| read_order(p)).transpose()?;
    let popts = PlanOptions { min_pack_bases: a.min_pack_bases, max_pack_bases: a.max_pack_bases };
    let (packs, refs) = if a.no_reference || a.anchors > 0 {
        let p = plan_packs(&fresh, order.as_ref(), &popts);
        let n = p.len();
        (p, vec![None; n])
    } else {
        let ar = Archive::open(&a.archive)?;
        gcompress::archive::plan_append(&ar.catalog, &retaxonomy, &fresh, order.as_ref(), &popts)
    };
    let est: u64 = fresh.iter().map(|g| g.est_bases).sum();
    eprintln!(
        "[append] {} new genomes (~{:.2} Gbp) in {} packs ({} with a reference pack); {} already present; {} to remove",
        fresh.len(),
        est as f64 / 1e9,
        packs.len(),
        refs.iter().filter(|r| r.is_some()).count(),
        skipped,
        remove.len()
    );
    let codec = CodecOptions { anchors: a.anchors, ..Default::default() };
    let params = format!("min_pack_bases={} max_pack_bases={} seq_codec=gseq anchors={} {:?}", a.min_pack_bases, a.max_pack_bases, a.anchors, codec.gseq);
    check_inputs(&fresh)?;
    let s = append_archive(&a.archive, &fresh, &packs, &refs, &BuildOptions { codec, params, verbose: !a.quiet, verify: a.verify }, &AppendOptions { remove, retaxonomy })?;
    eprintln!(
        "[append] done: +{} genomes in {} packs ({} with a reference pack; {:.3} GB raw), {} removed, {} reclassified; archive {:.3} -> {:.3} GB in {:.1} s",
        s.build.n_genomes,
        s.build.n_packs,
        s.with_reference,
        s.build.raw_bytes as f64 / 1e9,
        s.removed,
        s.retaxonomized,
        s.old_bytes as f64 / 1e9,
        s.build.archive_bytes as f64 / 1e9,
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}
