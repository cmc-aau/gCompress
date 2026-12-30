#![forbid(unsafe_code)]
use anyhow::{bail, Context, Result};
use clap::{Args, CommandFactory, Parser, Subcommand};
use log::{error, info, warn};
use gcompress::archive::{build_archive, Archive, BuildOptions};
use gcompress::pack::{CodecOptions, SeqCodec, STREAM_NAMES};
use gcompress::plan::{check_inputs, check_pack_sizes, plan_build, plan_packs, read_accessions, read_genomes_tsv, read_order, PlanOptions};
use gcompress::table::{CatColumn, ColType, GenomeView, NewTable, RawTable, ViewColumn, FIXED_COLUMNS};
use gcompress::{tar, timestamp};
use gcompress::progress::commas;
use std::collections::{BTreeMap, HashMap};
use std::io::Write;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::Arc;
use std::time::Instant;

mod logging;

#[derive(Parser)]
#[command(name = "gcompress", version, about = "Compressed, taxonomy-aware archives of genome assemblies")]
struct Cli {
    /// Worker threads (default: all cores; at most 4096)
    #[arg(short = 't', long, global = true, value_parser = clap::value_parser!(u16).range(1..=4096))]
    threads: Option<u16>,
    /// Memory to plan for, e.g. 64G or 800M: fewer packs are encoded or decoded at once when
    /// their estimated memory would exceed it. 0 sets no limit [default: 80% of the memory
    /// available at start: free memory, or the job's control group limit if lower]
    #[arg(long, global = true, value_name = "SIZE", value_parser = parse_size)]
    max_memory: Option<u64>,
    /// Log only warnings and errors, and show no progress
    #[arg(short, long, global = true)]
    quiet: bool,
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
    /// Summarise an archive: contents, taxa, sizes, packs and unused space
    Info(InfoArgs),
    /// Show archive statistics as key/value lines, with per-stream sizes
    Stats(StatsArgs),
    /// Decode every genome and check MD5s against the catalogue
    Verify(VerifyArgs),
    /// Write a new archive with a selection of genomes, copying their packs as they are
    Subset(SubsetArgs),
    /// Write a new archive without the space that appends left unused
    Compact(CompactArgs),
    /// Print a completion script for a shell
    Completions(CompletionsArgs),
    /// Add genomes to an archive in place, e.g. to bring it to a new release of a collection
    Append(AppendArgs),
    /// Remove the unfinished tail an interrupted `append` left behind
    Repair(RepairArgs),
    /// Order genomes by similarity within their species, and species within their lineage (for
    /// `build --order`)
    Order(OrderArgs),
    /// Add, drop, export or describe tables of per-genome metadata
    Table(TableArgs),
    /// Run an SQL query over the genomes and tables of an archive; prints TSV
    Sql(SqlArgs),
    /// Add or drop genes: gene calls kept as coordinates on the stored genomes (see
    /// `extract --files gff,genes,proteins`)
    Genes(GenesArgs),
    /// Benchmark the sequence codec on a list of FASTA files (development)
    #[command(hide = true)]
    CodecBench(CodecBenchArgs),
}

#[derive(Args)]
struct GenesArgs {
    #[command(subcommand)]
    cmd: GenesCmd,
}

#[derive(Subcommand)]
enum GenesCmd {
    /// Add genes from GFF files: Prodigal's (and Pyrodigal's and Prodigal-gv's), NCBI's with
    /// --profile ncbi, or any other caller's with --profile gff. Each GFF must have
    /// been called on the genome as stored, and state its translation table (or the genes table
    /// gives it); if any genome's genes are refused, every genome is still checked and nothing
    /// is written, unless --skip-refused
    Add(GenesAddArgs),
    /// Drop a gene set, or the genes of some genomes; the space is unused until `compact`
    Drop(GenesDropArgs),
}

#[derive(Args)]
struct GenesAddArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    /// Gene set: lowercase letters, digits and '_', e.g. prodigal. A new set is created
    set: String,
    /// Genes table, tab-separated: accession, GFF path, and optionally the translation table
    /// and the gene, protein and transcript FASTA paths (checked against what gCompress writes,
    /// apart from gene GC). The table is for CDS whose GFF line states none; with the ncbi and
    /// gff profiles, a CDS that states one keeps it. Plain, gzip or zstd files
    genes: PathBuf,
    /// Keep Prodigal's scores (decided when the set is created)
    #[arg(long)]
    gene_scores: bool,
    /// What the GFF files are: prodigal (Prodigal's GFF, with its gene and protein FASTA;
    /// Pyrodigal's and Prodigal-gv's too), ncbi (NCBI's GFF from PGAP, RefSeq or GenBank, with
    /// its cds_from_genomic and translated_cds FASTA) or gff (any GFF3, e.g. Bakta, Prokka,
    /// FragGeneScan, Balrog; the gene and protein FASTA take the form of the caller's files when
    /// they are given, else of the caller the GFF shows). Decided when the set is created
    #[arg(long, value_parser = ["prodigal", "ncbi", "gff"], default_value = "prodigal")]
    profile: String,
    /// Replace the genes of genomes that already have genes in the set
    #[arg(long)]
    replace: bool,
    /// If genes are refused, write every refused genome and why to this file (TSV)
    #[arg(long, value_name = "FILE")]
    refused: Option<PathBuf>,
    /// Store the genes of the genomes that fit, and skip those refused (by default nothing is
    /// written if any is refused). With --replace, a refused genome keeps its old genes
    #[arg(long)]
    skip_refused: bool,
}

#[derive(Args)]
struct GenesDropArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    set: String,
    /// Drop only the genes of the genomes in this file (one accession per line)
    #[arg(long)]
    list: Option<PathBuf>,
}

#[derive(Args)]
struct TableArgs {
    #[command(subcommand)]
    cmd: TableCmd,
}

#[derive(Subcommand)]
enum TableCmd {
    /// Add a table: one row per genome, keyed by accession (TSV, or CSV by name; plain,
    /// gzip or zstd). Several files are stacked by column name
    Add(TableAddArgs),
    /// Drop a table
    Drop(TableDropArgs),
    /// Write a table as TSV
    Export(TableExportArgs),
    /// List the tables, or the columns of one with their types (also `table list` and
    /// `table describe`)
    #[command(visible_aliases = ["list", "describe"])]
    Schema(TableSchemaArgs),
}

#[derive(Args)]
struct TableAddArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    /// Table name: lowercase letters, digits and '_', e.g. metadata
    name: String,
    /// Files to read
    #[arg(required = true)]
    files: Vec<PathBuf>,
    /// Column holding the accessions [default: `accession`, else the first column]
    #[arg(long)]
    key: Option<String>,
    /// Set column types instead of inferring them: COLUMN=TYPE, comma-separated, with TYPE
    /// one of integer, real, boolean, date, text
    #[arg(long, value_delimiter = ',', value_name = "COLUMN=TYPE", value_parser = parse_type)]
    types: Vec<(String, ColType)>,
    /// Also read this value as missing, in every column (repeatable), e.g. --null unknown.
    /// Empty cells, NA, N/A, na, n/a, and none and null in any case always are. With --merge
    /// it applies to FILES only: the values already stored stay as they are
    #[arg(long = "null", value_name = "VALUE")]
    nulls: Vec<String>,
    /// Replace the table of this name
    #[arg(long, conflicts_with = "merge")]
    replace: bool,
    /// Merge into the table of this name: the values in FILES replace its values for the same
    /// accession and column; its other rows are kept, and so is a genome's value in a column
    /// that the file with its row lacks. A column keeps its type: a value that does not fit
    /// is refused unless --types makes the column text
    #[arg(long)]
    merge: bool,
}

#[derive(Args)]
struct TableDropArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    name: String,
}

#[derive(Args)]
struct TableExportArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    name: String,
    /// Write to this file instead of stdout
    #[arg(short, long)]
    output: Option<PathBuf>,
    /// Only these columns, comma-separated
    #[arg(long, value_delimiter = ',')]
    columns: Vec<String>,
    /// Leave out the header row
    #[arg(long)]
    no_header: bool,
}

#[derive(Args)]
struct TableSchemaArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    /// A table, or `genomes` for every column SQL and `list --columns` can use [default:
    /// list the tables]
    name: Option<String>,
    /// Also show each column's range or most common values (decodes the table)
    #[arg(long)]
    summary: bool,
}

#[derive(Args)]
struct SqlArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    /// One query. `genomes` has a row per genome with the catalogue's columns and every
    /// table's; each table is also there by its own name. E.g. "SELECT genus, count(*) FROM
    /// genomes GROUP BY genus"
    query: String,
    /// Write CSV instead of TSV
    #[arg(long)]
    csv: bool,
    /// Leave out the header row
    #[arg(long)]
    no_header: bool,
    /// Stop the query if it runs longer than this many seconds [default: no limit]
    #[arg(long, value_name = "SECONDS", value_parser = parse_seconds)]
    timeout: Option<std::time::Duration>,
}

/// Seconds, for `--timeout`.
fn parse_seconds(s: &str) -> std::result::Result<std::time::Duration, String> {
    s.parse::<f64>().ok().filter(|v| v.is_finite() && *v > 0.0 && *v < 1e9).map(std::time::Duration::from_secs_f64).ok_or_else(|| "expected a number of seconds greater than 0, e.g. 60 or 0.5".to_string())
}

/// `SET=FILE` for `--genes`.
fn parse_genes_arg(s: &str) -> std::result::Result<(String, PathBuf), String> {
    let (set, file) = s.split_once('=').filter(|(a, b)| !a.is_empty() && !b.is_empty()).ok_or("expected SET=FILE")?;
    gcompress::genes::check_set_name(set).map_err(|e| e.to_string())?;
    Ok((set.to_string(), PathBuf::from(file)))
}

/// `NAME=FILE[,FILE...]` for `--table`.
fn parse_table_arg(s: &str) -> std::result::Result<(String, Vec<PathBuf>), String> {
    let Some((name, files)) = s.split_once('=') else {
        return Err("expected NAME=FILE[,FILE...]".into());
    };
    gcompress::table::check_table_name(name.trim()).map_err(|e| e.to_string())?;
    let files: Vec<PathBuf> = files.split(',').map(|f| PathBuf::from(f.trim())).filter(|f| !f.as_os_str().is_empty()).collect();
    if files.is_empty() {
        return Err("expected NAME=FILE[,FILE...]".into());
    }
    Ok((name.trim().to_string(), files))
}

/// `COLUMN=TYPE` for `--types`.
fn parse_type(s: &str) -> std::result::Result<(String, ColType), String> {
    let Some((c, t)) = s.rsplit_once('=') else {
        return Err("expected COLUMN=TYPE".into());
    };
    Ok((c.trim().to_string(), ColType::parse(t).map_err(|e| e.to_string())?))
}

#[derive(Args)]
struct RepairArgs {
    /// The archive (.gcz)
    archive: PathBuf,
}

#[derive(Args)]
struct SubsetArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    #[command(flatten)]
    sel: Selection,
    /// Output archive
    #[arg(short, long)]
    output: PathBuf,
    /// Replace the output archive if it already exists
    #[arg(long)]
    force: bool,
}

#[derive(Args)]
struct CompactArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    /// Output archive
    #[arg(short, long)]
    output: PathBuf,
    /// Replace the output archive if it already exists
    #[arg(long)]
    force: bool,
}

#[derive(Args)]
struct CompletionsArgs {
    shell: clap_complete::Shell,
}

#[derive(Args)]
struct AppendArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    /// TSV: accession, FASTA path, taxonomy[, genome size bp]. Genomes not yet in the
    /// archive are added; genomes already in it take this taxonomy (an empty one
    /// keeps the taxonomy stored). May be left out when only
    /// --remove, --meta, --ranks, --representative-column, --table, --genes or --representatives
    /// is given.
    #[arg(short, long, required_unless_present_any = ["remove", "meta", "table", "genes", "representatives", "ranks", "representative_column"])]
    genomes: Option<PathBuf>,
    /// Store a table of per-genome metadata, NAME=FILE[,FILE...] (repeatable); it replaces the
    /// table of that name. Rows are keyed by the column `accession`, else the first column
    #[arg(long, value_name = "NAME=FILE", value_parser = parse_table_arg)]
    table: Vec<(String, Vec<PathBuf>)>,
    /// Set a metadata value, KEY=VALUE (repeatable); `KEY=` removes the key
    #[arg(long, value_name = "KEY=VALUE", value_parser = parse_meta)]
    meta: Vec<(String, String)>,
    /// Name, or name anew, the ranks of the taxonomy, first to last, e.g.
    /// kingdom,phylum,class,order,family,genus,species: each is then a column of the genomes
    /// (`list --columns`, --where, SQL) and a rank for `taxa -r`, with the name at that place of
    /// a genome's lineage. Without it, lineages written d__...;p__...;...;s__... have the
    /// columns domain to species
    #[arg(long, value_name = "NAME,NAME,...")]
    ranks: Option<String>,
    /// Name the column that says which genomes are representatives (see --representatives);
    /// `representative` unless the archive was given another name
    #[arg(long, value_name = "NAME")]
    representative_column: Option<String>,
    /// Also drop archive genomes that are not in --genomes (catalogue only; space is kept)
    #[arg(long)]
    prune: bool,
    /// File with accessions to drop
    #[arg(long)]
    remove: Option<PathBuf>,
    /// Optional genome order for the new genomes (see `order`)
    #[arg(long)]
    order: Option<PathBuf>,
    /// Accessions of all representative genomes (for GTDB, the species representatives), new
    /// genomes and old: they replace those the
    /// archive has marked (see --representatives of extract and list), and among the new genomes
    /// they go to the front of their pack
    #[arg(long, visible_alias = "reps")]
    representatives: Option<PathBuf>,
    #[arg(long, default_value_t = 200_000_000)]
    min_pack_bases: u64,
    /// Split packs larger than this many bases (at most 4,000,000,000) [default: 2000000000;
    /// a pack that refers to one in the archive is split at the size of that one, but not below
    /// 250000000, so that the append does not wait for one large pack]
    #[arg(long, value_parser = clap::value_parser!(u64).range(1..=MAX_PACK_BASES))]
    max_pack_bases: Option<u64>,
    #[arg(long, default_value_t = 0)]
    anchors: usize,
    /// Cut new genomes into pieces of about this many bases (600000 if no number is given): see
    /// `gcompress build --pieces`
    #[arg(long, value_name = "BASES", num_args = 0..=1, default_missing_value = "600000", conflicts_with = "anchors", value_parser = clap::value_parser!(u64).range(MIN_PIECE..=MAX_PACK_BASES))]
    pieces: Option<u64>,
    /// Do not let new packs reference existing packs (larger, but every pack stays independent)
    #[arg(long)]
    no_reference: bool,
    /// Store genes too, SET=FILE: a genes table (see `gcompress genes add`). The table and the
    /// genes of its first genome are checked before anything is written, the rest once the
    /// genomes are stored; if genes are then refused, nothing is written to OUTPUT and the
    /// genomes are kept as OUTPUT.without-genes.gcz
    #[arg(long, value_name = "SET=FILE", value_parser = parse_genes_arg)]
    genes: Option<(String, PathBuf)>,
    /// With --genes, what the GFF files are: prodigal, ncbi (NCBI's, from PGAP, RefSeq or GenBank)
    /// or gff (any GFF3, e.g. Bakta or Prokka); see `gcompress genes add --profile`
    #[arg(long, requires = "genes", value_parser = ["prodigal", "ncbi", "gff"], default_value = "prodigal")]
    gene_profile: String,
    /// With --genes, keep Prodigal's scores
    #[arg(long, requires = "genes")]
    gene_scores: bool,
    /// Decode each new pack right after encoding it and check every genome against its input
    #[arg(long)]
    verify: bool,
    /// Change nothing: list on stdout what would be added (with its new pack and reference
    /// pack), restored, removed and reclassified
    #[arg(long)]
    dry_run: bool,
}

#[derive(Args)]
struct OrderArgs {
    /// TSV: accession, FASTA path (.gz ok), taxonomy[, genome size bp]; a header row is
    /// skipped if its first column is `accession`. The taxonomy is a lineage, its names
    /// separated by `;` (e.g. d__Bacteria;...;s__Escherichia coli), and may be empty; genomes
    /// with the same one are packed together
    #[arg(short, long)]
    genomes: PathBuf,
    /// Output: one accession per line
    #[arg(short, long)]
    output: PathBuf,
    /// Genomes are ordered among those with the same taxonomy (a species, where lineages end
    /// with one; all of them, where none has a taxonomy). Groups with fewer genomes than this
    /// keep accession order; only one genome of them is read, and with --tree none
    #[arg(long, default_value_t = 3)]
    min_group: usize,
    /// Only order groups with at least this many bases (e.g. the build's --max-pack-bases:
    /// groups that fit in one pack gain little from ordering)
    #[arg(long, default_value_t = 0)]
    min_group_bases: u64,
    /// Newick trees whose leaves are accessions (e.g. GTDB's bac120 and ar53 with the RS_ and
    /// GB_ taken off their leaves; .gz ok): lineages are written in leaf order of their
    /// genomes, and those with no genome in a tree follow in taxonomy order. Without a tree,
    /// species are ordered by similarity within their genus, genera within their family, and so
    /// on for whatever levels the lineages have, by one genome of each species
    #[arg(long)]
    tree: Vec<PathBuf>,
    /// k-mer length (1-31)
    #[arg(short, long, default_value_t = 21, value_parser = clap::value_parser!(u32).range(1..=31))]
    k: u32,
    /// Keep one in this many different k-mers of each genome in its FracMinHash sketch (at least
    /// 1). Where all genomes of a group are too small to keep about 1,000, more are kept
    #[arg(long, default_value_t = 1000, value_parser = clap::value_parser!(u64).range(1..))]
    scaled: u64,
    /// The most genomes in one tree of similarity (at least 2). A tree of 50,000 takes 10 GB of
    /// memory besides the sketches, and one of half as many a quarter of that. A larger group
    /// gets a tree of this many of its genomes, the most different ones, and the others are
    /// ordered around the nearest of these
    #[arg(long, default_value_t = 50_000, value_parser = at_least::<2>)]
    leaf_max: usize,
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
    /// Anchor mode: first N genomes are anchors; time single-genome decodes too
    #[arg(long, default_value_t = 0)]
    anchors: usize,
    /// Cut genomes into pieces of about this many bases, coded and decoded by all threads
    #[arg(long, value_name = "BASES", default_value_t = 0, conflicts_with = "anchors")]
    pieces: u64,
    /// zstd level (zstd codec)
    #[arg(long, default_value_t = 15)]
    level: i32,
}

#[derive(Args)]
struct BuildArgs {
    /// TSV: accession, FASTA path (.gz ok), taxonomy[, genome size bp]; a header row is
    /// skipped if its first column is `accession`. The taxonomy is a lineage, its names
    /// separated by `;` (e.g. d__Bacteria;...;s__Escherichia coli), and may be empty; genomes
    /// with the same one are packed together
    #[arg(short, long)]
    genomes: PathBuf,
    /// Output archive
    #[arg(short, long)]
    output: PathBuf,
    /// Optional genome order (one accession per line), applied among genomes with the same
    /// taxonomy
    #[arg(long)]
    order: Option<PathBuf>,
    /// Accessions of the representative genomes (for GTDB, the species representatives): they
    /// go to the front of their pack, so
    /// the genomes asked for most often need the least decoding, and are marked in the archive
    /// (see --representatives of extract and list)
    #[arg(long, visible_alias = "reps")]
    representatives: Option<PathBuf>,
    /// Pool genomes whose taxonomy has fewer than this many bases with those of taxonomic
    /// neighbours
    #[arg(long, default_value_t = 200_000_000)]
    min_pack_bases: u64,
    /// Split packs larger than this many bases (at most 4,000,000,000)
    #[arg(long, default_value_t = 2_000_000_000, value_parser = clap::value_parser!(u64).range(1..=MAX_PACK_BASES))]
    max_pack_bases: u64,
    /// Give each group of genomes with the same taxonomy that is larger than one pack a shared
    /// reference pack of about this many bases (500000000 if no number is given), which its other
    /// packs copy from: for collections with very many genomes of a species. The archive is then
    /// smaller, and reading one genome of such a group takes longer
    #[arg(long, value_name = "BASES", num_args = 0..=1, default_missing_value = "500000000", conflicts_with = "anchors", value_parser = clap::value_parser!(u64).range(1..=MAX_SHARED_REFERENCE))]
    shared_reference: Option<u64>,
    /// Sequence codec: gseq (reference matching + adaptive range coding) or zstd (fast, larger)
    #[arg(long, default_value = "gseq", value_parser = ["gseq", "zstd"])]
    seq_codec: String,
    /// gseq anchor mode: genomes after the first N of each pack reference only those N anchors
    /// and themselves, so a single genome decodes without the rest of its pack (0 = off)
    #[arg(long, default_value_t = 0)]
    anchors: usize,
    /// Cut genomes into pieces of about this many bases (600000 if no number is given), which
    /// several threads compress and read side by side. Packs are then 1-2% larger. With 8 threads,
    /// an archive of one pack is built and read about 3 times faster, and one genome is read about
    /// 4 times faster. A build takes less memory, but uses 20-55% more processor time: with many
    /// packs and enough memory for one on every thread, it may take longer
    #[arg(long, value_name = "BASES", num_args = 0..=1, default_missing_value = "600000", conflicts_with = "anchors", value_parser = clap::value_parser!(u64).range(MIN_PIECE..=MAX_PACK_BASES))]
    pieces: Option<u64>,
    /// zstd level for sequence data (zstd codec)
    #[arg(long, default_value_t = 15)]
    level: i32,
    /// Maximum zstd window log for sequence data (zstd codec)
    #[arg(long, default_value_t = 30)]
    window_log: u32,
    /// Record a metadata value in the archive, KEY=VALUE (repeatable), e.g. release=R232;
    /// `info` shows it
    #[arg(long, value_name = "KEY=VALUE", value_parser = parse_meta)]
    meta: Vec<(String, String)>,
    /// Name the ranks of the taxonomy, first to last, e.g.
    /// kingdom,phylum,class,order,family,genus,species: each is then a column of the genomes
    /// (`list --columns`, --where, SQL) and a rank for `taxa -r`, with the name at that place of
    /// a genome's lineage. Without it, lineages written d__...;p__...;...;s__... have the
    /// columns domain to species
    #[arg(long, value_name = "NAME,NAME,...")]
    ranks: Option<String>,
    /// The name of the column that says which genomes are representatives (see
    /// --representatives), in `list --columns`, --where and SQL
    #[arg(long, value_name = "NAME", default_value = gcompress::table::REPRESENTATIVE)]
    representative_column: String,
    /// Store a table of per-genome metadata, NAME=FILE[,FILE...] (repeatable): TSV, or CSV by
    /// name; plain, gzip or zstd. Rows are keyed by the column `accession`, else the first
    /// column; see `gcompress table add` for more options
    #[arg(long, value_name = "NAME=FILE", value_parser = parse_table_arg)]
    table: Vec<(String, Vec<PathBuf>)>,
    /// Store genes too, SET=FILE: a genes table (see `gcompress genes add`). The table and the
    /// genes of its first genome are checked before anything is written, the rest once the
    /// genomes are stored; if genes are then refused, the archive is left as it was
    #[arg(long, value_name = "SET=FILE", value_parser = parse_genes_arg)]
    genes: Option<(String, PathBuf)>,
    /// With --genes, what the GFF files are: prodigal, ncbi (NCBI's, from PGAP, RefSeq or GenBank)
    /// or gff (any GFF3, e.g. Bakta or Prokka); see `gcompress genes add --profile`
    #[arg(long, requires = "genes", value_parser = ["prodigal", "ncbi", "gff"], default_value = "prodigal")]
    gene_profile: String,
    /// With --genes, keep Prodigal's scores
    #[arg(long, requires = "genes")]
    gene_scores: bool,
    /// Leave out a genome whose input file cannot be read (missing, unreadable, truncated
    /// gzip, bzip2 or xz) and build the rest; the genomes left out are written to
    /// OUTPUT.failed.tsv, a genome table for `append`, and the exit status is 1
    #[arg(long)]
    keep_going: bool,
    /// Write nothing: check what a build checks before it writes (the output path, the
    /// tables, the genes table, pack sizes and every input file) and print the packing plan
    #[arg(long)]
    dry_run: bool,
    /// Decode each pack right after encoding it and check every genome against its input
    #[arg(long)]
    verify: bool,
    /// Replace the output archive if it already exists
    #[arg(short, long)]
    force: bool,
}

#[derive(Args)]
struct Selection {
    /// Select every genome (with --where: every genome for which it is true)
    #[arg(long, conflicts_with_all = ["taxon", "genome", "list", "sql"])]
    all: bool,
    /// Select genomes in a taxon, e.g. "g__Escherichia" or a ';'-separated prefix (repeatable)
    #[arg(long)]
    taxon: Vec<String>,
    /// Select genomes by accession (repeatable, or separated by commas)
    #[arg(long, value_delimiter = ',')]
    genome: Vec<String>,
    /// File with one accession per line; `-` reads them from stdin
    #[arg(long)]
    list: Option<PathBuf>,
    /// Keep the genomes for which this SQL expression is true; with --taxon, --genome, --list
    /// or --sql, only among those. Any column of `gcompress table schema ARCHIVE genomes`, e.g.
    /// "checkm2_completeness >= 95 AND checkm2_contamination < 5",
    /// "ncbi_country LIKE 'Denmark%'", "genus = 'Escherichia' AND contigs = 1"
    #[arg(long = "where", value_name = "EXPR")]
    where_: Option<String>,
    /// Select the genomes whose accessions an SQL query returns (its first column), e.g.
    /// "SELECT accession FROM genomes ORDER BY bases DESC LIMIT 10"
    #[arg(long, value_name = "QUERY")]
    sql: Option<String>,
    /// Keep the representative genomes: of the whole archive, or among the genomes selected
    /// otherwise. For archives told which these are (`--representatives FILE` of build or append)
    #[arg(long, visible_alias = "reps")]
    representatives: bool,
}

#[derive(Args)]
struct ExtractArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    #[command(flatten)]
    sel: Selection,
    /// Write one <accession>.fna[.gz] per genome into this directory
    #[arg(short = 'O', long, conflicts_with = "stdout")]
    outdir: Option<PathBuf>,
    /// With -O or --tar, file each genome under directories made from its accession, as on the
    /// NCBI FTP site: GCF_000005845.2 goes to GCF/000/005/845/, so no directory has more than
    /// 1,000 entries (the last holds the versions of one assembly)
    #[arg(long)]
    nested: bool,
    /// With -O, keep the files already there and extract only the genomes whose files are
    /// missing: an extract that was stopped is resumed. Files are written under a temporary
    /// name and renamed when complete, so one that exists is whole
    #[arg(long)]
    skip_existing: bool,
    /// Write a contig, or part of one, to stdout as FASTA: ACCESSION:CONTIG or
    /// ACCESSION:CONTIG:FROM-TO, counted from 1 with both ends included. May be repeated
    #[arg(long, value_name = "REGION", conflicts_with_all = ["all", "taxon", "genome", "list", "where_", "sql", "representatives", "outdir", "tar", "gzip", "nested", "verify", "null", "files", "set", "require_genes", "skip_existing", "caller_gc", "keep_going"])]
    region: Vec<String>,
    /// File of regions, one per line (see --region)
    #[arg(long, value_name = "FILE", conflicts_with_all = ["all", "taxon", "genome", "list", "where_", "sql", "representatives", "outdir", "tar", "gzip", "nested", "verify", "null", "files", "set", "require_genes", "skip_existing", "caller_gc", "keep_going"])]
    regions: Option<PathBuf>,
    /// Write all selected genomes, concatenated, to stdout (see --tar and --tag-headers for
    /// ways to keep the genomes apart)
    #[arg(short = 'c', long)]
    stdout: bool,
    /// Write a tar stream to stdout with one <accession>.fna[.gz] member per genome
    #[arg(long, conflicts_with_all = ["outdir", "null"])]
    tar: bool,
    /// Put the genome accession and SEP (default '|') in front of every sequence name:
    /// ">contig_1 ..." becomes ">GCF_000005845.2|contig_1 ..."
    #[arg(long, value_name = "SEP", num_args = 0..=1, require_equals = true, default_missing_value = "|")]
    tag_headers: Option<String>,
    /// gzip the output at this level (1-9); with --stdout, one gzip member per genome. Most
    /// genomes are written by an encoder for DNA, faster and smaller than any level, and the
    /// level then has no effect; gene files and genomes in very many contigs use it
    #[arg(long, value_parser = clap::value_parser!(u32).range(1..=9))]
    gzip: Option<u32>,
    /// Check MD5 of every extracted genome
    #[arg(long)]
    verify: bool,
    /// Skip the genomes and genes that cannot be read because the archive is damaged, and
    /// extract the rest. Each damaged pack is reported, and the exit status is 1
    #[arg(long)]
    keep_going: bool,
    /// With --keep-going, write every genome skipped to this file (TSV: accession, pack, what
    /// is lost, problem)
    #[arg(long, value_name = "FILE", requires = "keep_going")]
    damaged: Option<PathBuf>,
    /// Decode but discard output (throughput test)
    #[arg(long, conflicts_with_all = ["outdir", "stdout", "tar"])]
    null: bool,
    /// What to write for each genome, comma-separated: genome (its FASTA, <accession>.fna; the
    /// default), and from its genes gff, genes and proteins (the GFF, gene FASTA and protein
    /// FASTA: <accession>_protein.gff, .fna and .faa for Prodigal's genes;
    /// <accession>_genomic.gff, _cds_from_genomic.fna and _translated_cds.faa for NCBI's) and
    /// transcripts (the RNAs of the GFF, spliced: <accession>_rna_from_genomic.fna for NCBI's,
    /// .transcripts.fna for other callers'; Prodigal's genes have none)
    #[arg(long, value_delimiter = ',', value_parser = ["genome", "gff", "genes", "proteins", "transcripts"], default_value = "genome")]
    files: Vec<String>,
    /// The gene set to write genes from, when the archive has several
    #[arg(long, value_name = "SET")]
    set: Option<String>,
    /// A selected genome without genes is an error (by default it is skipped, and counted)
    #[arg(long)]
    require_genes: bool,
    /// Write each gene's gc_cont as the gene caller computed it, so that the files are byte for
    /// byte the caller's (with a set that keeps scores). By default it is the GC of the gene
    /// itself, which Prodigal and Pyrodigal miscount on the minus strand. Prodigal's profile only
    #[arg(long)]
    caller_gc: bool,
}

#[derive(Args)]
struct ListArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    #[command(flatten)]
    sel: Selection,
    /// Print a table: accession, pack, fasta_bytes, contigs, bases and taxonomy
    #[arg(short, long)]
    long: bool,
    /// Print a table with these columns, comma-separated: accession, pack, index, fasta_bytes,
    /// contigs, bases, md5, verbatim, representative, taxonomy, the ranks (domain, phylum,
    /// class, order, family, genus, species, or those the archive names: see `info`),
    /// genes (or genes_SET with several gene sets), and any column of the archive's tables
    #[arg(long, value_delimiter = ',', value_name = "COLUMNS", conflicts_with = "long")]
    columns: Vec<String>,
    /// Print one line per contig: accession, contig, length and description (the rest of its
    /// header line). Reads the start of each pack; no sequence is decoded
    #[arg(long, conflicts_with_all = ["long", "columns"])]
    contigs: bool,
    /// Leave out the header row of --long, --columns and --contigs
    #[arg(long)]
    no_header: bool,
}

/// The metadata that names the ranks and the column of representatives, from the options of
/// `build` and `append`, after `meta`: an option given replaces a `--meta` of the same key.
fn with_view_names(meta: &[(String, String)], ranks: Option<&str>, representative: Option<&str>) -> Vec<(String, String)> {
    use gcompress::table::{META_RANKS, META_REPRESENTATIVE, REPRESENTATIVE};
    let mut out = meta.to_vec();
    if let Some(r) = ranks {
        out.push((META_RANKS.to_string(), r.split(',').map(str::trim).collect::<Vec<_>>().join(",")));
    }
    if let Some(r) = representative {
        // the usual name is not stored: an archive without the key has it
        out.push((META_REPRESENTATIVE.to_string(), if r.trim() == REPRESENTATIVE { String::new() } else { r.trim().to_string() }));
    }
    out
}

/// `KEY=VALUE` for `--meta`. Keys and values end up in one line of text each, so neither may
/// hold a line break or a tab, and a key holds no space or '='.
fn parse_meta(s: &str) -> std::result::Result<(String, String), String> {
    let Some((k, v)) = s.split_once('=') else { return Err("expected KEY=VALUE".into()) };
    let (k, v) = (k.trim(), v.trim());
    if k.is_empty() || k.chars().any(|c| c.is_whitespace() || c.is_control()) {
        return Err("the key must not be empty or contain spaces".into());
    }
    if v.chars().any(|c| c.is_control()) {
        return Err("the value must not contain tabs or line breaks".into());
    }
    Ok((k.to_string(), v.to_string()))
}

/// A size in bytes: a number with an optional K, M, G or T suffix (powers of 1024).
fn parse_size(s: &str) -> std::result::Result<u64, String> {
    let t = s.trim().trim_end_matches(['B', 'b']).trim_end_matches(['i', 'I']);
    let (digits, shift) = match t.chars().last().map(|c| c.to_ascii_uppercase()) {
        Some('K') => (&t[..t.len() - 1], 10),
        Some('M') => (&t[..t.len() - 1], 20),
        Some('G') => (&t[..t.len() - 1], 30),
        Some('T') => (&t[..t.len() - 1], 40),
        _ => (t, 0),
    };
    let n: f64 = digits.trim().parse().map_err(|_| "expected a size such as 64G, 800M or 0".to_string())?;
    if !n.is_finite() || n < 0.0 {
        return Err("expected a size such as 64G, 800M or 0".into());
    }
    Ok((n * (1u64 << shift) as f64) as u64)
}

/// The memory budget in use: `--max-memory`, or 80% of what is available (the smaller of the
/// kernel's MemAvailable and the limits of this process's control group,
/// [`gcompress::sysmem`]). `None`: no limit.
static MAX_MEMORY: std::sync::OnceLock<Option<u64>> = std::sync::OnceLock::new();

fn max_memory() -> Option<u64> {
    *MAX_MEMORY.get().unwrap_or(&None)
}


/// Open an archive for a command. It is never dropped: freeing the catalogue of a large
/// archive entry by entry takes tens of milliseconds, which the exit of the process does at once.
fn open_archive(path: &std::path::Path) -> Result<std::mem::ManuallyDrop<Arc<Archive>>> {
    let mut ar = Archive::open(path)?;
    ar.max_memory = max_memory();
    Ok(std::mem::ManuallyDrop::new(Arc::new(ar)))
}

/// [`open_archive`] for a command that changes the archive (see [`Archive::open_to_change`]).
fn open_to_change(path: &std::path::Path) -> Result<std::mem::ManuallyDrop<Arc<Archive>>> {
    let mut ar = Archive::open_to_change(path)?;
    ar.max_memory = max_memory();
    Ok(std::mem::ManuallyDrop::new(Arc::new(ar)))
}

/// Whether `path` can be read a second time: a regular file, not stdin, a named pipe or the
/// `/dev/fd/N` of a shell's `<(...)`, which are empty once read.
fn readable_twice(path: &std::path::Path) -> bool {
    path.as_os_str() != "-" && path.is_file()
}

/// The accessions of a selection made only of `--genome` and `--list` (not `--list -`, which
/// can be read once only), normalised; `None` for any other selection.
fn accessions_only(sel: &Selection) -> Result<Option<Vec<String>>> {
    if sel.all || !sel.taxon.is_empty() || sel.sql.is_some() || sel.where_.is_some() || sel.representatives || sel.list.as_ref().is_some_and(|p| !readable_twice(p)) || (sel.genome.is_empty() && sel.list.is_none()) {
        return Ok(None);
    }
    let mut accs: Vec<String> = sel.genome.iter().map(|a| gcompress::catalog::normalize_accession(a).to_string()).collect();
    if let Some(p) = &sel.list {
        accs.extend(read_accessions(p)?);
    }
    Ok(Some(accs))
}

/// Open an archive for a command that reads only the genomes `wanted` names (review E7): only
/// those genomes are parsed from the catalogue. If one of them is not in the archive, it is
/// opened whole, for the suggestions of what was meant, unless `misses_ok`.
fn open_archive_for(path: &std::path::Path, wanted: Option<Vec<String>>, misses_ok: bool) -> Result<std::mem::ManuallyDrop<Arc<Archive>>> {
    let Some(wanted) = wanted else { return open_archive(path) };
    let set: std::collections::HashSet<&str> = wanted.iter().map(|a| a.as_str()).filter(|a| !a.is_empty()).collect();
    let mut ar = Archive::open_only(path, &set)?;
    log::debug!("Read {} of the {} genomes named from the catalogue.", ar.catalog.genomes.len(), set.len());
    if ar.catalog.genomes.len() < set.len() && !misses_ok {
        return open_archive(path);
    }
    ar.max_memory = max_memory();
    Ok(std::mem::ManuallyDrop::new(Arc::new(ar)))
}

#[derive(Args)]
struct TaxaArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    #[command(flatten)]
    sel: Selection,
    /// The rank to list: one the archive names (see `build --ranks`), a prefix its lineages
    /// are written with (g for g__Escherichia; domain to species stand for d to s), or a place
    /// in the lineage counted from 1 [default: the last name of each lineage, which is the
    /// species where lineages end with one]
    #[arg(short, long)]
    rank: Option<String>,
}

#[derive(Args)]
struct StatsArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    /// Print the pack table instead: id, genomes, FASTA bytes, archive bytes, reference pack
    #[arg(long)]
    packs: bool,
}

#[derive(Args)]
struct InfoArgs {
    /// The archive (.gcz)
    archive: PathBuf,
}

#[derive(Args)]
struct VerifyArgs {
    /// The archive (.gcz)
    archive: PathBuf,
    /// Only check the checksums of the packs and the catalogue: reads the whole archive but
    /// decodes nothing, so it finds damaged bytes, not a genome that decodes wrongly
    #[arg(long)]
    quick: bool,
    /// If the archive is damaged, write every genome that cannot be read, or whose genes
    /// cannot, to this file (TSV: accession, pack, what is lost, problem)
    #[arg(long, value_name = "FILE")]
    damaged: Option<PathBuf>,
}

/// Upper limit of `--max-pack-bases`. A pack's sequence is one gseq stream of fewer than 2^32
/// residues; this leaves 7% for genome sizes that are estimates.
const MAX_PACK_BASES: u64 = 4_000_000_000;
/// The largest `--shared-reference`: the packs that copy from it share its position space.
const MAX_SHARED_REFERENCE: u64 = MAX_PACK_BASES / 2;
/// The smallest `--pieces`: with smaller ones an archive is much larger, and no faster.
const MIN_PIECE: u64 = 10_000;

/// `--pieces` as the build parameters of an archive have it.
fn pieces_param(codec: &CodecOptions) -> String {
    if codec.pieces > 0 { format!(" pieces={}", codec.pieces) } else { String::new() }
}

/// clap parser for a count with a lower bound.
fn at_least<const MIN: usize>(s: &str) -> std::result::Result<usize, String> {
    match s.parse::<usize>() {
        Ok(v) if v >= MIN => Ok(v),
        Ok(_) => Err(format!("must be at least {MIN}")),
        Err(e) => Err(e.to_string()),
    }
}

impl Cmd {
    /// Commands that can run for long: their log starts with the version, the command line
    /// and the threads, and ends with the time taken. Quick lookups (list, taxa, info, stats)
    /// log only warnings and errors.
    fn announce(&self) -> bool {
        let quick_table = matches!(self, Cmd::Table(t) if matches!(t.cmd, TableCmd::Export(_) | TableCmd::Schema(_)));
        !quick_table && !matches!(self, Cmd::List(_) | Cmd::Taxa(_) | Cmd::Info(_) | Cmd::Stats(_) | Cmd::Completions(_) | Cmd::Sql(_))
    }
}

fn main() {
    // Ctrl-C and SIGTERM remove the temporary files of builds and extracts
    gcompress::cleanup::on_signals();
    let start_time = Instant::now();
    let cli = Cli::parse();
    let level = if cli.quiet { log::LevelFilter::Warn } else { log::LevelFilter::Info };
    if let Err(e) = logging::setup_logger(level) {
        eprintln!("Failed to setup logger: {e}");
        std::process::exit(1);
    }
    let announce = cli.cmd.announce();
    if let Err(e) = run(cli) {
        // A closed pipe (e.g. `gcompress extract ... -c | head`) is not an error.
        let broken_pipe = e
            .chain()
            .any(|c| c.downcast_ref::<std::io::Error>().is_some_and(|io| io.kind() == std::io::ErrorKind::BrokenPipe));
        if broken_pipe {
            std::process::exit(0);
        }
        error!("{e:#}");
        std::process::exit(1);
    }
    if announce {
        info!("Execution time: {:.2} seconds", start_time.elapsed().as_secs_f64());
        info!("Done.");
    }
}

fn run(cli: Cli) -> Result<()> {
    if let Some(t) = cli.threads {
        rayon::ThreadPoolBuilder::new().num_threads(usize::from(t)).build_global()?;
    }
    if cli.cmd.announce() {
        info!("{} v{}", env!("CARGO_PKG_NAME"), env!("CARGO_PKG_VERSION"));
        info!("{}", std::env::args_os().map(|a| a.to_string_lossy().into_owned()).collect::<Vec<String>>().join(" "));
        info!("Using {} threads.", rayon::current_num_threads());
    }
    let budget = match cli.max_memory {
        Some(0) => None,
        Some(b) => Some(b),
        None => gcompress::sysmem::default_budget(),
    };
    let _ = MAX_MEMORY.set(budget);
    match cli.cmd {
        Cmd::Build(a) => cmd_build(a),
        Cmd::Extract(a) => cmd_extract(a),
        Cmd::List(a) => cmd_list(a),
        Cmd::Taxa(a) => cmd_taxa(a),
        Cmd::Info(a) => cmd_info(a),
        Cmd::Stats(a) => cmd_stats(a),
        Cmd::Verify(a) => cmd_verify(a),
        Cmd::Subset(a) => cmd_subset(a),
        Cmd::Compact(a) => cmd_compact(a),
        Cmd::Completions(a) => {
            let mut text = Vec::new();
            clap_complete::generate(a.shell, &mut Cli::command(), "gcompress", &mut text);
            let mut out = std::io::stdout().lock();
            out.write_all(&text)?;
            out.flush()?;
            Ok(())
        }
        Cmd::Append(a) => cmd_append(a),
        Cmd::Repair(a) => cmd_repair(a),
        Cmd::Order(a) => cmd_order(a),
        Cmd::Table(a) => match a.cmd {
            TableCmd::Add(a) => cmd_table_add(a),
            TableCmd::Drop(a) => cmd_table_drop(a),
            TableCmd::Export(a) => cmd_table_export(a),
            TableCmd::Schema(a) => cmd_table_schema(a),
        },
        Cmd::Sql(a) => cmd_sql(a),
        Cmd::Genes(a) => match a.cmd {
            GenesCmd::Add(a) => cmd_genes_add(a),
            GenesCmd::Drop(a) => cmd_genes_drop(a),
        },
        Cmd::CodecBench(a) => cmd_codec_bench(a),
    }
}

/// Log how many of the accessions of `--order` or `--representatives` (`file`, read into
/// `listed`) are genomes to be stored. When none is, `build` (`strict`) refuses the file, which
/// is likely the wrong one; `append` warns, since its new genomes may be few.
fn report_listed<'a>(genomes: &[gcompress::plan::InputGenome], file: Option<&std::path::Path>, listed: Option<impl Iterator<Item = &'a String>>, strict: bool) -> Result<()> {
    let (Some(file), Some(listed)) = (file, listed) else { return Ok(()) };
    let wanted: std::collections::HashSet<&str> = genomes.iter().map(|g| g.accession.as_str()).collect();
    let (mut n, mut hit) = (0u64, 0u64);
    // the first few, for a hint if none is found
    let mut again: Vec<&String> = Vec::new();
    for a in listed {
        n += 1;
        hit += u64::from(wanted.contains(a.as_str()));
        if again.len() < 100 {
            again.push(a);
        }
    }
    let what = if strict { "in the genome table" } else { "among the new genomes" };
    if hit == 0 && n > 0 {
        let msg = format!("none of the {} accessions of {} is {what}{}", commas(n), file.display(), gcompress::catalog::source_prefix_hint(again.iter().map(|a| a.as_str()), &|a| wanted.contains(a)));
        if strict {
            bail!("{msg}");
        }
        warn!("{msg}");
    } else {
        info!("{}: {} accessions, {} of them {what} ({} genomes).", file.display(), commas(n), commas(hit), commas(genomes.len() as u64));
    }
    Ok(())
}

/// Genomes with CRLF line ends are stored as they are, which costs space and contig access.
fn warn_crlf(n: usize) {
    if n > 0 {
        warn!("{} CRLF line ends and {} stored byte for byte, which takes several times the space and leaves {} contigs out of `list --contigs` and --region; converted to LF (e.g. with dos2unix), {} would be stored like the others.", if n == 1 { "1 genome has".to_string() } else { format!("{} genomes have", commas(n as u64)) }, if n == 1 { "is" } else { "are" }, if n == 1 { "its" } else { "their" }, if n == 1 { "it" } else { "they" });
    }
}

/// The name of a file, without the directories it is in: what an archive keeps of its inputs,
/// since it may be published.
fn file_name(p: &std::path::Path) -> String {
    p.file_name().map_or_else(|| p.display().to_string(), |n| n.to_string_lossy().into_owned())
}

/// `text` with every path in it cut to its file name, for archives that hold whole paths.
fn without_dirs(text: &str) -> String {
    let cut = |w: &str| match w.rfind('/') {
        Some(at) => format!("{}{}", w.find('=').filter(|&i| i < at).map_or("", |i| &w[..=i]), &w[at + 1..]),
        None => w.to_string(),
    };
    text.split_inclusive([' ', ';', ',']).map(cut).collect()
}

fn cmd_build(mut a: BuildArgs) -> Result<()> {
    if !a.dry_run {
        check_writable_output(&a.output, Some(a.force))?;
    }
    // the names of the ranks and of the column of representatives are metadata of the archive
    let given = with_view_names(&a.meta, a.ranks.as_deref(), Some(&a.representative_column));
    a.meta.clear();
    gcompress::archive::merge_meta(&mut a.meta, &given);
    gcompress::table::ViewNames::from_meta(&a.meta)?;
    if a.keep_going && a.dry_run {
        bail!("--keep-going applies to a build that writes; --dry-run writes nothing");
    }
    info!("Reading genome table from file:");
    let genomes = read_genomes_tsv(&a.genomes)?;
    let est: u64 = genomes.iter().map(|g| g.est_bases).sum();
    info!(" - {} genomes, ~{:.2} Gbp", commas(genomes.len() as u64), est as f64 / 1e9);
    let order = a.order.as_ref().map(|p| read_order(p)).transpose()?;
    let representatives: std::collections::HashSet<String> =
        a.representatives.as_ref().map(|p| read_accessions(p)).transpose()?.unwrap_or_default().into_iter().collect();
    report_listed(&genomes, a.order.as_deref(), order.as_ref().map(|o| o.keys()), true)?;
    report_listed(&genomes, a.representatives.as_deref(), Some(representatives.iter()), true)?;
    if order.is_none() && genomes.len() > 1 && genomes.iter().all(|g| g.taxonomy.is_empty()) {
        // the taxonomy is what puts similar genomes in the same pack
        warn!("No genome has a taxonomy and no order is given: genomes are packed in the order of their accessions, which may leave similar genomes far apart. `gcompress order` writes an order by similarity for --order, and the archive is then smaller. Smaller packs (--max-pack-bases 250000000) make an archive of mixed genomes quicker to build and to read single genomes from.");
    }
    check_pack_options(a.min_pack_bases, a.max_pack_bases)?;
    if a.shared_reference.is_some() && a.seq_codec != "gseq" {
        bail!("--shared-reference needs the gseq codec");
    }
    if a.pieces.is_some() && a.seq_codec != "gseq" {
        bail!("--pieces needs the gseq codec");
    }
    let popts = PlanOptions { min_pack_bases: a.min_pack_bases, max_pack_bases: a.max_pack_bases, shared_reference: a.shared_reference, representatives: representatives.clone(), ..Default::default() };
    if a.shared_reference.is_some() {
        info!("Choosing the genomes of shared reference packs, for groups with the same taxonomy that are larger than one pack.");
    }
    let (packs, references) = plan_build(&genomes, order.as_ref(), &popts)?;
    info!("Planned {} packs (min {} / max {} bases).", commas(packs.len() as u64), a.min_pack_bases, a.max_pack_bases);
    if a.shared_reference.is_some() {
        let shared: std::collections::BTreeSet<u32> = references.iter().flatten().copied().collect();
        match shared.len() {
            0 => info!(" - No group needs one, or its genomes are larger than a reference pack: --shared-reference changes nothing."),
            n => info!(" - {} copy from {}.", plural(references.iter().flatten().count() as u64, "pack", "packs"), plural(n as u64, "shared reference pack", "shared reference packs")),
        }
    }
    if a.dry_run {
        return build_dry_run(&a, &genomes, &packs, &references);
    }
    if a.output.exists() && !a.force {
        bail!("{} already exists; use --force to replace it", a.output.display());
    }
    // tables are read first: a bad table should not cost a build
    let (tables, gene_rows) = build_tables_and_genes(&a, &genomes, &packs)?;
    let genes = match (&a.genes, gene_rows) {
        (Some((set, file)), Some(rows)) => Some(gcompress::archive::BuildGenes {
            rows,
            options: gcompress::archive::GeneAddOptions { set: set.clone(), scores: a.gene_scores.then_some(true), source: file_name(file), profile: gcompress::genes::profile_by_name(&a.gene_profile)?, ..Default::default() },
        }),
        _ => None,
    };
    let seq_codec = if a.seq_codec == "zstd" { SeqCodec::Zstd } else { SeqCodec::Gseq };
    if seq_codec == SeqCodec::Gseq {
        check_pack_sizes(&genomes, &packs, &reference_bases(&genomes, &packs, &references))?;
    }
    let codec = CodecOptions { seq_level: a.level, max_window_log: a.window_log, seq_codec, anchors: a.anchors, pieces: a.pieces.unwrap_or(0), ..Default::default() };
    let seq_desc = match seq_codec {
        SeqCodec::Zstd => format!("zstd level={} window_log={} ldm={}", codec.seq_level, codec.max_window_log, codec.long_distance),
        SeqCodec::Gseq => format!("gseq anchors={}{} {:?}", codec.anchors, pieces_param(&codec), codec.gseq),
    };
    let params = format!(
        "min_pack_bases={} max_pack_bases={}{} seq_codec={} order={}{}",
        a.min_pack_bases,
        a.max_pack_bases,
        a.shared_reference.map(|b| format!(" shared_reference={b}")).unwrap_or_default(),
        seq_desc,
        a.order.as_ref().map(|p| file_name(p)).unwrap_or_else(|| "taxonomy+accession".into()),
        if a.representatives.is_some() { " representatives=first" } else { "" }
    );
    info!("Encoding {} packs{}.", commas(packs.len() as u64), if a.verify { ", checking each against its input" } else { "" });
    let built = build_archive(&genomes, &packs, &a.output, &BuildOptions { codec, params, verbose: true, verify: a.verify, meta: a.meta.clone(), max_memory: max_memory(), tables, force: a.force, keep_going: a.keep_going, representatives, references, genes });
    // an archive whose genes were refused is kept under another name, and is reported like any
    let (s, written, failure) = match built {
        Ok(s) => (s, a.output.clone(), None),
        Err(e) => {
            let mut g = e.downcast::<gcompress::archive::GenesNotStored>()?;
            (std::mem::take(&mut g.summary), g.kept.clone(), Some(g))
        }
    };

    info!("Wrote {}:", written.display());
    info!(
        " - {} genomes in {} packs, {:.3} GB -> {:.3} GB ({:.1}x); {} genomes stored verbatim",
        commas(s.n_genomes as u64),
        commas(s.n_packs as u64),
        s.raw_bytes as f64 / 1e9,
        s.archive_bytes as f64 / 1e9,
        s.raw_bytes as f64 / s.archive_bytes as f64,
        s.raw_mode_genomes
    );
    warn_crlf(s.crlf_genomes);
    for (i, name) in STREAM_NAMES.iter().enumerate() {
        info!(" - stream {:4}: {:>15} -> {:>13} bytes", name, s.stream_raw[i], s.stream_comp[i]);
    }
    let mut list = a.output.as_os_str().to_owned();
    list.push(".failed.tsv");
    let list = PathBuf::from(list);
    if a.keep_going && s.failed.is_empty() {
        // from an earlier build of this archive
        let _ = std::fs::remove_file(&list);
    }
    if !s.failed.is_empty() {
        let mut text = String::new();
        for (k, &(gi, ref why)) in s.failed.iter().enumerate() {
            let g = &genomes[gi];
            text.push_str(&format!("{}\t{}\t{}\n", g.accession, g.path, g.taxonomy));
            if k < gcompress::catalog::MISSES_SHOWN {
                warn!("Left out: {why}.");
            }
        }
        if s.failed.len() > gcompress::catalog::MISSES_SHOWN {
            warn!("... and {} more left out.", commas((s.failed.len() - gcompress::catalog::MISSES_SHOWN) as u64));
        }
        std::fs::write(&list, text).with_context(|| format!("writing {}", list.display()))?;
    }
    if let (Some((set, _)), Some(genes)) = (&a.genes, &s.genes) {
        report_genes_added(set, genes);
    }
    let left_out = (!s.failed.is_empty()).then(|| {
        format!(
            "{} could not be read and {} left out of {} (--keep-going); they are listed in {}, which `gcompress append {} -g {}` takes once their files are fixed",
            plural(s.failed.len() as u64, "genome", "genomes"),
            if s.failed.len() == 1 { "was" } else { "were" },
            written.display(),
            list.display(),
            written.display(),
            list.display()
        )
    });
    if let Some(e) = failure {
        if let Some(why) = left_out {
            warn!("{why}.");
        }
        return Err(e.into());
    }
    if let Some(why) = left_out {
        bail!(why);
    }
    Ok(())
}

/// The tables and the genes table of a build, read and checked against the genomes planned.
#[allow(clippy::type_complexity)]
fn build_tables_and_genes(a: &BuildArgs, genomes: &[gcompress::plan::InputGenome], packs: &[Vec<usize>]) -> Result<(Vec<NewTable>, Option<Vec<gcompress::genes::GeneRow>>)> {
    let known: std::collections::HashSet<&str> = genomes.iter().map(|g| gcompress::catalog::normalize_accession(&g.accession)).collect();
    // a table's rows are stored in catalogue order: the order of the packs planned
    let planned: HashMap<&str, u64> = packs.iter().flatten().enumerate().map(|(i, &g)| (gcompress::catalog::normalize_accession(&genomes[g].accession), i as u64)).collect();
    let tables = read_table_args(&a.table, &|acc| planned.get(acc).copied())?;
    let entries: Vec<_> = tables.iter().map(|t| t.entry.clone()).collect();
    let new: Vec<&str> = entries.iter().map(|t| t.name.as_str()).collect();
    say_renamed(None, &entries, &with_gene_set(&[], a.genes.as_ref().map(|g| g.0.as_str())), &gcompress::table::ViewNames::from_meta(&a.meta)?, &new);
    let gene_rows = match &a.genes {
        Some((set, file)) => Some(read_genes_arg(set, file, &a.gene_profile, a.gene_scores, &|acc| known.contains(acc), None)?),
        None => None,
    };
    if let (Some((set, _)), Some(rows), true) = (&a.genes, &gene_rows, a.dry_run) {
        // a build that writes checks this itself, before it encodes
        let paths: HashMap<&str, &str> = genomes.iter().map(|g| (gcompress::catalog::normalize_accession(&g.accession), g.path.as_str())).collect();
        check_first_genes(set, rows, &a.gene_profile, a.gene_scores, &|acc| gcompress::archive::read_genome_file(paths[acc]))?;
    }
    Ok((tables, gene_rows))
}

/// The size of the pack that each pack copies from; 0 without one.
fn reference_bases(genomes: &[gcompress::plan::InputGenome], packs: &[Vec<usize>], references: &[Option<u32>]) -> Vec<u64> {
    references.iter().map(|r| r.map_or(0, |r| packs[r as usize].iter().map(|&g| genomes[g].est_bases).sum())).collect()
}

/// `build --dry-run` (review U8): every check a build makes before it writes, each reported,
/// then the packing plan on stdout: pack, genomes, bases, first and last taxon, and the pack it
/// copies from.
fn build_dry_run(a: &BuildArgs, genomes: &[gcompress::plan::InputGenome], packs: &[Vec<usize>], references: &[Option<u32>]) -> Result<()> {
    let mut problems = 0;
    let mut check = |what: &str, r: Result<()>| {
        if let Err(e) = r {
            error!("{what}: {e:#}");
            problems += 1;
        }
    };
    check("output", check_writable_output(&a.output, Some(a.force)));
    if a.genes.is_some() {
        check("output", gcompress::archive::check_without_genes(&a.output, a.force));
    }
    check("tables and genes", build_tables_and_genes(a, genomes, packs).map(|_| ()));
    if a.seq_codec != "zstd" {
        check("pack sizes", check_pack_sizes(genomes, packs, &reference_bases(genomes, packs, references)));
    }
    check("input files", check_inputs(genomes));
    let mut out = std::io::stdout().lock();
    for (i, p) in packs.iter().enumerate() {
        let b: u64 = p.iter().map(|&g| genomes[g].est_bases).sum();
        let first = &genomes[p[0]].taxonomy;
        let last = &genomes[*p.last().unwrap()].taxonomy;
        let reference = references[i].map_or_else(|| "-".to_string(), |r| r.to_string());
        writeln!(out, "{i}\t{}\t{b}\t{}\t{}\t{reference}", p.len(), first.rsplit(';').next().unwrap_or(""), last.rsplit(';').next().unwrap_or(""))?;
    }
    out.flush()?;
    if problems > 0 {
        bail!("the dry run found {}; nothing was written", plural(problems, "problem (above)", "problems (above)"));
    }
    info!("The dry run found no problems: the output can be written, and every input file, table and gene file read.");
    Ok(())
}

/// `s` as a log line: its first letter in upper case, and a full stop unless it asks.
fn sentence(s: &str) -> String {
    let mut c = s.chars();
    let mut out: String = c.next().map_or_else(String::new, |f| f.to_uppercase().chain(c).collect());
    if !out.ends_with('?') {
        out.push('.');
    }
    out
}

/// Returns selected genome ids and the number of requested taxa and accessions that matched
/// nothing (each is named in a warning).
///
/// `--taxon`, `--genome`, `--list` and `--sql` add to each other; `--where` then keeps those of
/// their genomes for which it is true (of all genomes when it is given alone or with `--all`).
fn select(ar: &Arc<Archive>, sel: &Selection, default_all: bool) -> Result<(Vec<u32>, usize)> {
    let sources = !sel.taxon.is_empty() || !sel.genome.is_empty() || sel.list.is_some() || sel.sql.is_some();
    let any = sel.all || sources || sel.where_.is_some() || sel.representatives;
    if !any && !default_all {
        bail!("nothing selected: use --all, --taxon, --genome, --list, --representatives, --where or --sql");
    }
    if sel.representatives && !ar.catalog.has_representatives() {
        // a metadata table may tell
        let column = gcompress::table::view_columns(&ar.catalog.tables, &ar.catalog.gene_sets, &gcompress::table::ViewNames::of(&ar.catalog)).into_iter().find(|(n, c)| matches!(c, ViewColumn::Table(..)) && n.to_lowercase().contains("representative"));
        let hint = column.map_or(String::new(), |(n, _)| format!(", or select by the column of its metadata with --where {n}"));
        bail!("the archive does not say which genomes are representatives; `gcompress append ARCHIVE --representatives FILE` stores it{hint}");
    }
    let reps = |ids: Vec<u32>| -> Vec<u32> {
        match sel.representatives {
            true => ids.into_iter().filter(|&id| ar.catalog.genomes[id as usize].representative).collect(),
            false => ids,
        }
    };
    if !sources {
        let all = || reps((0..ar.catalog.genomes.len() as u32).collect());
        return match &sel.where_ {
            Some(w) => Ok((sql_where(ar, sel.representatives.then(all), w)?, 0)),
            None => Ok((all(), 0)),
        };
    }
    let mut ids = Vec::new();
    let mut empty_taxa = 0;
    for t in &sel.taxon {
        let v = ar.catalog.genomes_in_taxon(t);
        if v.is_empty() {
            warn!("{}", sentence(&ar.catalog.taxon_miss(t)));
            empty_taxa += 1;
        }
        ids.extend(v);
    }
    let mut accs: Vec<String> = sel.genome.clone();
    if let Some(p) = &sel.list {
        let listed = read_accessions(p)?;
        if listed.is_empty() {
            bail!("--list: {} lists no accessions", p.display());
        }
        accs.extend(listed);
    }
    if sel.genome.iter().any(|a| gcompress::catalog::normalize_accession(a).is_empty()) {
        bail!("--genome: the accession is empty");
    }
    let mut missing = Vec::new();
    if let Some(q) = &sel.sql {
        let rows = sql_accessions(ar, q)?;
        // a first column of something else than accessions is a mistake, not a list of misses
        let (found, not_found) = ar.resolve_accessions(rows.iter().map(|s| s.as_str()).filter(|s| !s.trim().is_empty()));
        if found.is_empty() && !not_found.is_empty() {
            bail!("--sql: none of the {} values of the query's first column is an accession of the archive (the first is {:?}); put the accession first, e.g. SELECT accession FROM genomes WHERE ...", commas(not_found.len() as u64), not_found[0]);
        }
        ids.extend(found);
        missing.extend(not_found);
    }
    let (found, not_found) = ar.resolve_accessions(accs.iter().map(|s| s.as_str()));
    missing.extend(not_found);
    for m in ar.catalog.accession_misses(&missing) {
        warn!("{}", sentence(&m));
    }
    ids.extend(found);
    ids.sort_unstable();
    ids.dedup();
    ids = reps(ids);
    if let Some(w) = &sel.where_ {
        ids = sql_where(ar, Some(ids), w)?;
    }
    Ok((ids, empty_taxa + missing.len()))
}

#[cfg(feature = "sql")]
fn sql_where(ar: &Arc<Archive>, ids: Option<Vec<u32>>, expr: &str) -> Result<Vec<u32>> {
    let view = Arc::new(GenomeView::new(Arc::clone(ar))?);
    let mut found = gcompress::sql::Sql::open(view, ids)?.ids_where(expr).context("--where")?;
    found.sort_unstable();
    found.dedup();
    if found.is_empty() {
        warn!("No genomes match --where{}.", no_match_hint(expr, ar));
    }
    Ok(found)
}

/// What to add to "nothing was found" for a query with a rank prefix where none belongs, or with
/// a name that a table's column has too.
#[cfg(feature = "sql")]
fn no_match_hint(sql: &str, ar: &Archive) -> String {
    let hints = [gcompress::sql::prefix_hint(sql, &gcompress::table::ViewNames::of(&ar.catalog)), gcompress::sql::shadow_hint(sql, &ar.catalog)];
    hints.into_iter().flatten().map(|h| format!("; {h}")).collect()
}

#[cfg(feature = "sql")]
fn sql_accessions(ar: &Arc<Archive>, query: &str) -> Result<Vec<String>> {
    let view = Arc::new(GenomeView::new(Arc::clone(ar))?);
    let rows = gcompress::sql::Sql::open(view, None)?.first_column(query).context("--sql")?;
    if rows.is_empty() {
        warn!("The query returned no genomes{}.", no_match_hint(query, ar));
    }
    Ok(rows)
}

#[cfg(not(feature = "sql"))]
fn sql_where(_: &Arc<Archive>, _: Option<Vec<u32>>, _: &str) -> Result<Vec<u32>> {
    bail!("--where needs a gcompress built with SQL (the `sql` feature)")
}

#[cfg(not(feature = "sql"))]
fn sql_accessions(_: &Arc<Archive>, _: &str) -> Result<Vec<String>> {
    bail!("--sql needs a gcompress built with SQL (the `sql` feature)")
}

/// Say which columns of the tables have another name than their own where `--where`, `list
/// --columns` and SQL's `genomes` show all columns together: of the tables `new`, and of the
/// others those whose name there was not the same `before`.
fn say_renamed(before: Option<&gcompress::catalog::Catalog>, tables: &[gcompress::table::TableEntry], gene_sets: &[gcompress::genes::GeneSet], names: &gcompress::table::ViewNames, new: &[&str]) {
    use gcompress::table::{renamed_columns, ViewNames};
    let old = before.map(|c| renamed_columns(&c.tables, &c.gene_sets, &ViewNames::of(c))).unwrap_or_default();
    let all = renamed_columns(tables, gene_sets, names);
    for t in tables {
        let is_new = new.contains(&t.name.as_str());
        for by_catalog in [true, false] {
            let cols: Vec<_> = all.iter().filter(|r| r.table == t.name && r.by_catalog == by_catalog && (is_new || !old.iter().any(|o| (&o.table, &o.column, &o.shown) == (&r.table, &r.column, &r.shown)))).collect();
            if cols.is_empty() {
                continue;
            }
            let mut shown: Vec<String> = cols.iter().take(12).map(|r| format!("{} is {}", r.column, r.shown)).collect();
            if cols.len() > shown.len() {
                shown.push(format!("and {} more", cols.len() - shown.len()));
            }
            warn!(
                "Table {}: {} {}{} another name in --where, `list --columns` and SQL's genomes, where {} of the same name: {}.",
                t.name,
                plural(cols.len() as u64, "column", "columns"),
                if is_new { "" } else { "now " },
                if cols.len() == 1 { "has" } else { "have" },
                if by_catalog { "the archive has its own column" } else { "another table has a column" },
                shown.join(", ")
            );
        }
    }
}

/// The gene sets `held` with a new one `added`, by name: what [`say_renamed`] needs of them.
fn with_gene_set(held: &[gcompress::genes::GeneSet], added: Option<&str>) -> Vec<gcompress::genes::GeneSet> {
    let mut sets = held.to_vec();
    if let Some(name) = added.filter(|n| !held.iter().any(|s| s.name == *n)) {
        sets.push(gcompress::genes::GeneSet { name: name.to_string(), ..Default::default() });
    }
    sets
}

/// Read the tables of `--table NAME=FILE,...`, keeping the rows whose accession `known`
/// accepts, and log what was read.
fn read_table_args(specs: &[(String, Vec<PathBuf>)], rank: &(dyn Fn(&str) -> Option<u64> + Sync)) -> Result<Vec<NewTable>> {
    let mut out = Vec::new();
    for (name, files) in specs {
        out.push(read_table(name, files, None, &[], &[], None, rank)?);
    }
    Ok(out)
}

/// Read one table from `files` (merged into `merge_into` if given) and log what was read.
/// `rank` is a genome's place in the catalogue (the order the rows are stored in), `None` for
/// an accession the archive does not hold.
fn read_table(name: &str, files: &[PathBuf], key: Option<&str>, types: &[(String, ColType)], nulls: &[String], merge_into: Option<RawTable>, rank: &(dyn Fn(&str) -> Option<u64> + Sync)) -> Result<NewTable> {
    info!("Reading table {name} from {}.", files.iter().map(|f| f.display().to_string()).collect::<Vec<_>>().join(", "));
    let mut raw = RawTable::read(files).with_context(|| format!("table {name}"))?;
    raw.set_key(key).with_context(|| format!("table {name}"))?;
    // --null says how these files write a missing value, not what stored values mean
    raw.set_missing(nulls);
    if let Some(old) = merge_into {
        raw = old.merge(raw);
    }
    let source = files.iter().map(|f| f.file_name().map_or_else(|| f.display().to_string(), |n| n.to_string_lossy().into_owned())).collect::<Vec<_>>().join(", ");
    let (t, rep) = gcompress::table::encode_raw_ranked(name, &raw, types, &[], rank, &source).with_context(|| format!("table {name}"))?;
    info!(" - {} rows, {} columns; {} stored", commas(rep.rows_kept as u64), t.entry.columns.len(), scaled(t.blob.len() as u64, "B"));
    if rep.not_in_archive > 0 {
        let n = rep.not_in_archive as u64;
        warn!("Table {name}: {} for genomes not in the archive {} left out.", plural(n, "row", "rows"), if n == 1 { "was" } else { "were" });
        if let Some((first, k)) = &rep.prefixed {
            warn!("Table {name}: {} of them {} in the archive without the prefix of {first}. Prefixes are not removed: take them off in the file and add the table again.", commas(*k as u64), if *k == 1 { "is" } else { "are" });
        }
    }
    if rep.no_key > 0 {
        let n = rep.no_key as u64;
        warn!("Table {name}: {} with no accession {} left out.", plural(n, "row", "rows"), if n == 1 { "was" } else { "were" });
    }
    for (column, why) in &rep.notes {
        warn!("Table {name}, column {column}: {why}.");
    }
    // the inferred types, by type (review U10): a column read as text by surprise shows here
    let mut by_type: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    for c in t.entry.columns.iter().skip(1) {
        by_type.entry(c.ty.name()).or_default().push(&c.name);
    }
    for (ty, cols) in &by_type {
        let shown: Vec<&str> = cols.iter().take(12).copied().collect();
        let more = if cols.len() > shown.len() { format!(", and {} more", cols.len() - shown.len()) } else { String::new() };
        info!(" - {}: {}{more}", plural(cols.len() as u64, &format!("{ty} column"), &format!("{ty} columns")), shown.join(", "));
    }
    Ok(t)
}

/// What the stdout writer thread receives for one genome: a tar header (or nothing) and the
/// genome's bytes.
type StdoutItem = (Option<Vec<u8>>, Vec<u8>);

/// `extract --region`: contigs and parts of contigs as FASTA on stdout, in the order asked for.
fn extract_regions(ar: &Archive, a: &ExtractArgs) -> Result<()> {
    use gcompress::archive::Region;
    let mut specs = a.region.clone();
    if let Some(p) = &a.regions {
        specs.extend(read_accessions(p)?);
    }
    let (mut regions, mut failed) = (Vec::new(), 0usize);
    for s in &specs {
        match s.parse::<Region>() {
            Ok(r) => regions.push((s, r)),
            Err(e) => {
                warn!("{e:#}");
                failed += 1;
            }
        }
    }
    let wanted: Vec<Region> = regions.iter().map(|(_, r)| r.clone()).collect();
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    for ((spec, region), fetched) in regions.iter().zip(ar.fetch_regions(&wanted)) {
        let r = match fetched {
            Ok(r) => r,
            Err(e) => {
                warn!("{spec}: {e:#}");
                failed += 1;
                continue;
            }
        };
        out.write_all(b">")?;
        if let Some(sep) = &a.tag_headers {
            write!(out, "{}{sep}", region.accession)?;
        }
        match region.range {
            // the contig as it is in the genome's file
            None => out.write_all(&r.header)?,
            Some(_) => write!(out, "{}:{}-{}", region.contig, r.from, r.to)?,
        }
        out.write_all(b"\n")?;
        for line in r.seq.chunks(r.width.max(1) as usize) {
            out.write_all(line)?;
            out.write_all(b"\n")?;
        }
    }
    out.flush()?;
    if failed > 0 {
        bail!("{failed} of {} regions could not be extracted", specs.len());
    }
    Ok(())
}

fn cmd_extract(a: ExtractArgs) -> Result<()> {
    let t0 = Instant::now();
    let regions = !a.region.is_empty() || a.regions.is_some();
    let wanted = match regions {
        // the accessions of the regions; a region that does not parse is reported later
        true if a.regions.as_ref().is_none_or(|p| readable_twice(p)) => {
            let mut specs = a.region.clone();
            if let Some(p) = &a.regions {
                specs.extend(read_accessions(p)?);
            }
            Some(specs.iter().filter_map(|s| s.parse::<gcompress::archive::Region>().ok()).map(|r| gcompress::catalog::normalize_accession(&r.accession).to_string()).collect())
        }
        true => None,
        false => accessions_only(&a.sel)?,
    };
    if let Some(p) = &a.damaged {
        check_list_output("--damaged", "damaged", DAMAGED_HEADER, p)?;
    }
    let ar = open_archive_for(&a.archive, wanted, regions)?;
    if regions {
        if let Some(sep) = &a.tag_headers {
            if sep.chars().any(|c| c.is_whitespace() || c.is_control()) {
                bail!("--tag-headers: the separator must not contain whitespace (the accession would no longer be part of the sequence name)");
            }
        }
        return extract_regions(&ar, &a);
    }
    let (ids, n_missing) = select(&ar, &a.sel, false)?;
    if ids.is_empty() && n_missing == 0 {
        bail!("no genomes selected");
    }
    let to_stdout = a.stdout || a.tar;
    if a.outdir.is_none() && !to_stdout && !a.null {
        bail!("choose an output: -O <dir>, --stdout, --tar or --null");
    }
    if a.nested && a.outdir.is_none() && !a.tar {
        bail!("--nested arranges the files written by -O <dir> or --tar; it has no meaning for other outputs");
    }
    if a.skip_existing && a.outdir.is_none() {
        bail!("--skip-existing keeps the files already in the -O <dir>; it has no meaning for other outputs");
    }
    if let Some(sep) = &a.tag_headers {
        if sep.chars().any(|c| c.is_whitespace() || c.is_control()) {
            bail!("--tag-headers: the separator must not contain whitespace (the accession would no longer be part of the sequence name)");
        }
    }
    let gz = if a.gzip.is_some() { ".gz" } else { "" };
    let want_genome = a.files.iter().any(|f| f == "genome");
    let want = gcompress::genes::Want { gff: a.files.iter().any(|f| f == "gff"), fna: a.files.iter().any(|f| f == "genes"), faa: a.files.iter().any(|f| f == "proteins"), rna: a.files.iter().any(|f| f == "transcripts"), checked: false, caller_gc: a.caller_gc };
    if a.caller_gc && !(want.gff || want.fna || want.faa) {
        bail!("--caller-gc applies to gene files (--files gff, genes or proteins)");
    }
    let want_genes = want.gff || want.fna || want.faa || want.rna;
    let n_kinds = want_genome as usize + want.gff as usize + want.fna as usize + want.faa as usize + want.rna as usize;
    if n_kinds > 1 && a.stdout && !a.tar {
        bail!("--stdout writes one kind of file; use -O or --tar for several");
    }
    let gene_reader = match want_genes {
        true => Some(gcompress::archive::GeneReader::new(&ar, ar.gene_set(a.set.as_deref())?, &ids)?),
        false => None,
    };
    if let Some(r) = &gene_reader {
        if want.rna && r.profile() == gcompress::genes::PROFILE_PRODIGAL {
            bail!("--files transcripts: these are Prodigal's genes, which have no transcripts");
        }
        if a.caller_gc && r.profile() != gcompress::genes::PROFILE_PRODIGAL {
            bail!("--caller-gc applies to Prodigal's GFF files; this gene set has another profile, whose files have no gc_cont");
        }
        let without = ids.iter().filter(|&&id| !r.has(&ar.catalog.genomes[id as usize])).count();
        if without > 0 && a.require_genes {
            let first: Vec<&str> = ids.iter().map(|&id| &ar.catalog.genomes[id as usize]).filter(|g| !r.has(g)).take(10).map(|g| g.accession.as_str()).collect();
            bail!("{} of the selected genomes have no genes: {}{}", commas(without as u64), first.join(", "), if without > 10 { ", ..." } else { "" });
        }
    }
    if let (Some(r), true, true, None) = (&gene_reader, a.stdout && !a.tar, want.fna || want.faa || want.rna, &a.tag_headers) {
        // gene names are those of the contigs with a number, and `contig_1` is in many genomes
        if ids.iter().filter(|&&id| r.has(&ar.catalog.genomes[id as usize])).take(2).count() > 1 {
            warn!("Writing the genes of several genomes to one stream: names such as contig_1_1 may occur in more than one of them. --tag-headers puts the genome's accession in front of each name.");
        }
    }
    let no_genes = AtomicU64::new(0);
    let losses = Losses::default();
    let id_of = |g: &gcompress::catalog::GenomeEntry| ar.catalog.genomes.binary_search_by_key(&(g.pack, g.index), |x| (x.pack, x.index)).ok().map(|i| i as u32);
    if a.outdir.is_some() || a.tar {
        // accessions become file names: refuse any that would leave the output directory
        for &id in &ids {
            gcompress::catalog::check_accession(&ar.catalog.genomes[id as usize].accession)?;
        }
    }
    // where each genome's file goes; with --nested, an accession that is not of the form
    // GCF_000005845.2 stays at the top
    let sub_of = |accession: &str| gcompress::catalog::nested_dir(accession).filter(|_| a.nested);
    let dir_of = |accession: &str| match sub_of(accession) {
        Some(sub) => a.outdir.as_ref().unwrap().join(sub),
        None => a.outdir.clone().unwrap(),
    };
    // the names of a genome's files, from --files (no gene files for a genome without genes)
    let profile = gene_reader.as_ref().map_or(gcompress::genes::PROFILE_PRODIGAL, |r| r.profile());
    let [sg, sn, sa, sr] = gcompress::genes::file_suffixes(profile);
    let names_of = |g: &gcompress::catalog::GenomeEntry| -> Vec<String> {
        let mut v = Vec::new();
        if want_genome {
            v.push(format!("{}.fna{gz}", g.accession));
        }
        if gene_reader.as_ref().is_some_and(|r| r.has(g)) {
            for (on, suffix) in [(want.gff, sg), (want.fna, sn), (want.faa, sa), (want.rna, sr)] {
                if on {
                    v.push(format!("{}{suffix}{gz}", g.accession));
                }
            }
        }
        v
    };
    let mut ids = ids;
    let mut tmp = None;
    if let Some(d) = &a.outdir {
        let had_files = std::fs::read_dir(d).is_ok_and(|mut r| r.next().is_some());
        if a.skip_existing {
            use rayon::prelude::*;
            let before = ids.len();
            ids = ids
                .into_par_iter()
                .filter(|&id| {
                    let g = &ar.catalog.genomes[id as usize];
                    let dir = dir_of(&g.accession);
                    // a genome with no files to write (no genes) is left for the warning below
                    let names = names_of(g);
                    names.is_empty() || !names.iter().all(|n| dir.join(n).exists())
                })
                .collect();
            if ids.len() < before {
                info!("Skipping {} genomes whose files are all in {} already.", commas((before - ids.len()) as u64), d.display());
            }
        } else if had_files {
            warn!("{} is not empty: files of the same names are replaced (--skip-existing keeps them and extracts only the genomes whose files are missing).", d.display());
        }
        std::fs::create_dir_all(d).with_context(|| format!("creating {}", d.display()))?;
        tmp = Some(TmpDirs::new(d));
    }
    let mut skipped = 0;
    if let (Some(r), false) = (&gene_reader, want_genome) {
        // nothing is written for a genome without genes: it need not be decoded
        let before = ids.len();
        ids.retain(|&id| r.has(&ar.catalog.genomes[id as usize]));
        skipped = (before - ids.len()) as u64;
    }
    // tar members carry the archive's creation time, so the same archive gives the same members
    // (their order in the stream follows the decoding threads, and varies)
    let mtime = timestamp::parse(&ar.catalog.created).unwrap_or_else(timestamp::now_secs);
    let bytes = AtomicU64::new(0);
    let complete = AtomicBool::new(false);
    info!("Extracting {} genomes.", commas(ids.len() as u64));
    let progress = gcompress::progress::Progress::new("Extracting genomes", ids.len() as u64, gcompress::progress::Unit::Items);
    // stdout has one writer thread fed through a bounded queue, so decoding threads hand over
    // whole genomes instead of queueing on a lock around the pipe
    let (tx, rx) = std::sync::mpsc::sync_channel::<StdoutItem>(64);
    let (decoded, written) = std::thread::scope(|s| {
        let complete = &complete;
        let writer = s.spawn(move || -> std::io::Result<()> {
            // the end of a stream takes up to a record and a block (see `tar::trailer`)
            const ZEROS: [u8; tar::RECORD as usize + tar::BLOCK] = [0; tar::RECORD as usize + tar::BLOCK];
            let mut out = std::io::stdout().lock();
            let mut n = 0u64;
            for (head, body) in rx {
                if let Some(h) = head {
                    out.write_all(&h)?;
                    out.write_all(&body)?;
                    let pad = tar::padding(body.len() as u64);
                    out.write_all(&ZEROS[..pad])?;
                    n += (h.len() + body.len() + pad) as u64;
                } else {
                    out.write_all(&body)?;
                }
            }
            if a.tar && complete.load(Ordering::Relaxed) {
                out.write_all(&ZEROS[..tar::trailer(n)])?;
            } else if a.tar {
                // A genome failed. Tar readers take end of input between members as a normal
                // end, so `gcompress extract --tar | tar -x` would succeed with some genomes
                // missing. Announce a member and leave out its bytes: readers then fail too.
                let h = tar::header("EXTRACT_FAILED", tar::RECORD, mtime).map_err(std::io::Error::other)?;
                out.write_all(&h)?;
            }
            out.flush()
        });
        let gene_gz = [format!("{sn}.gz"), format!("{sr}.gz")];
        // one file of one genome: tagged, compressed and sent where it goes
        let emit = |g: &gcompress::catalog::GenomeEntry, name: String, data: &mut Vec<u8>, fasta: bool| -> Result<()> {
            // genome FASTA, not the gene files, whose headers deflate's matches shorten. The level
            // is zlib's: this encoder has none
            let dna = name.ends_with(".fna.gz") && !gene_gz.iter().any(|x| name.ends_with(x.as_str())) && !g.raw_mode && a.gzip.is_some() && gcompress::dnagz::suits(data);
            bytes.fetch_add(data.len() as u64, Ordering::Relaxed);
            if a.null {
                return Ok(());
            }
            if let (Some(sep), true) = (&a.tag_headers, fasta) {
                let tag = [g.accession.as_bytes(), sep.as_bytes()].concat();
                *data = gcompress::fasta::tag_headers(&tag, data);
            }
            if to_stdout {
                let body = match a.gzip {
                    Some(_) if dna => gcompress::dnagz::gzip(data),
                    Some(level) => {
                        let mut e = flate2::write::GzEncoder::new(Vec::with_capacity(data.len() / 3), flate2::Compression::new(level));
                        e.write_all(data)?;
                        e.finish()?
                    }
                    None => std::mem::take(data),
                };
                let head = match a.tar {
                    true => {
                        let dir = sub_of(&g.accession).map_or_else(String::new, |sub| sub + "/");
                        Some(tar::header(&format!("{dir}{name}"), body.len() as u64, mtime)?)
                    }
                    false => None,
                };
                return tx.send((head, body)).map_err(|_| anyhow::anyhow!("stdout closed"));
            }
            // Written under a temporary name and renamed when complete: a file that has its
            // final name is never partial, whatever stops the run. The temporary file is made
            // in a directory of the thread's own, so that making it does not wait on the
            // output directory, which the rename then changes once (review E8).
            let dir = dir_of(&g.accession);
            let path = dir.join(&name);
            let tmp_name = format!(".{name}.{}.tmp", std::process::id());
            let write_at = |tmp: &std::path::Path| -> std::io::Result<()> {
                let _registered = gcompress::cleanup::register(tmp);
                let r = (|| {
                    match a.gzip {
                        Some(_) if dna => std::fs::write(tmp, gcompress::dnagz::gzip(data))?,
                        Some(level) => {
                            let f = std::fs::File::create(tmp)?;
                            let mut e = flate2::write::GzEncoder::new(std::io::BufWriter::new(f), flate2::Compression::new(level));
                            e.write_all(data)?;
                            e.finish()?.flush()?;
                        }
                        None => std::fs::write(tmp, &data[..])?,
                    }
                    match std::fs::rename(tmp, &path) {
                        // a --nested directory is made when its first file arrives
                        Err(e) if e.kind() == std::io::ErrorKind::NotFound && !dir.exists() => {
                            std::fs::create_dir_all(&dir)?;
                            std::fs::rename(tmp, &path)
                        }
                        r => r,
                    }
                })();
                if r.is_err() {
                    let _ = std::fs::remove_file(tmp);
                }
                r
            };
            let r = match tmp.as_ref().and_then(|t| t.own()) {
                // another file system under the output directory: the temporary file goes next to the file
                Some(own) => match write_at(&own.join(&tmp_name)) {
                    Err(e) if e.kind() == std::io::ErrorKind::CrossesDevices => write_at(&dir.join(&tmp_name)),
                    r => r,
                },
                None => write_at(&dir.join(&tmp_name)),
            };
            r.map_err(|e| anyhow::Error::from(e).context(format!("writing {}", path.display())))
        };
        let damaged = |pack: u32, lost: &[u32], e: anyhow::Error| {
            if !a.keep_going {
                return Err(e.context("the archive is damaged (`gcompress verify` lists what is lost; --keep-going extracts the rest)"));
            }
            progress.inc(lost.len() as u64);
            losses.add(pack, lost.iter().copied(), None, &format!("{e:#}"));
            Ok(())
        };
        let decoded = ar.par_for_each_or(&ids, gcompress::archive::Each { verify: a.verify, slow: want_genes, prepare: Some(&|p| gene_reader.iter().for_each(|r| r.prepare(p))), ..Default::default() }, damaged, |g, data| {
            progress.inc(1);
            let mut no_file = false;
            let files = match &gene_reader {
                Some(r) => match r.files(g, data, want, a.verify) {
                    Err(e) if a.keep_going => {
                        no_file = true;
                        losses.add(g.pack, id_of(g), Some(r.set()), &gene_problem(&e, g));
                        None
                    }
                    f => f?,
                },
                None => None,
            };
            if gene_reader.is_some() && files.is_none() && !no_file {
                no_genes.fetch_add(1, Ordering::Relaxed);
            }
            if want_genome {
                emit(g, format!("{}.fna{gz}", g.accession), data, true)?;
            }
            if let Some(mut f) = files {
                let [sg, sn, sa, sr] = gcompress::genes::file_suffixes(gene_reader.as_ref().map_or(gcompress::genes::PROFILE_PRODIGAL, |r| r.profile()));
                if want.gff {
                    emit(g, format!("{}{sg}{gz}", g.accession), &mut f.gff, false)?;
                }
                if want.fna {
                    emit(g, format!("{}{sn}{gz}", g.accession), &mut f.fna, true)?;
                }
                if want.faa {
                    emit(g, format!("{}{sa}{gz}", g.accession), &mut f.faa, true)?;
                }
                if want.rna {
                    emit(g, format!("{}{sr}{gz}", g.accession), &mut f.rna, true)?;
                }
            }
            Ok(())
        });
        complete.store(decoded.is_ok(), Ordering::Relaxed);
        drop(tx);
        (decoded, writer.join().expect("stdout writer panicked"))
    });
    // a failed write is the cause; the decoders only saw the queue close
    drop(progress);
    drop(tmp);
    written.context("writing to stdout")?;
    decoded?;
    let el = t0.elapsed().as_secs_f64();
    let b = bytes.load(Ordering::Relaxed);
    info!("Extracted {} genomes, {:.3} GB in {:.2} s ({:.0} MB/s).", commas((ids.len() - losses.genomes()) as u64), b as f64 / 1e9, el, b as f64 / 1e6 / el);
    skipped += no_genes.load(Ordering::Relaxed);
    if skipped > 0 {
        warn!("{} of the selected genomes have no genes; no gene files were written for them.", commas(skipped));
    }
    let lost = losses.report(&ar, a.damaged.as_deref())?;
    if n_missing > 0 {
        bail!("{n_missing} requested taxa or accessions not found in the archive{}", lost.map_or_else(String::new, |l| format!("; the archive is damaged: {l}")));
    }
    if let Some(l) = lost {
        bail!("the archive is damaged: {l}; the rest was extracted");
    }
    Ok(())
}

/// The problem of a gene file, without the genome's name in front: genomes with the same
/// problem are reported together.
fn gene_problem(e: &anyhow::Error, g: &gcompress::catalog::GenomeEntry) -> String {
    let s = format!("{e:#}");
    s.strip_prefix(&format!("genes of {}: ", g.accession)).map_or(s.clone(), String::from)
}

/// Directories for the temporary files of `extract -O`, one per thread, under
/// `<outdir>/.gcompress-<pid>.tmp/`, made when a thread first writes and removed at the end.
/// A thread whose directory cannot be made writes its temporary files next to their final ones.
struct TmpDirs {
    root: PathBuf,
    made: bool,
    slots: Vec<std::sync::OnceLock<Option<(PathBuf, gcompress::cleanup::TempFile)>>>,
    _root_guard: gcompress::cleanup::TempFile,
}

impl TmpDirs {
    fn new(outdir: &std::path::Path) -> TmpDirs {
        let root = outdir.join(format!(".gcompress-{}.tmp", std::process::id()));
        let guard = gcompress::cleanup::register(&root);
        let made = std::fs::create_dir(&root).is_ok();
        TmpDirs { root, made, slots: (0..=rayon::current_num_threads()).map(|_| std::sync::OnceLock::new()).collect(), _root_guard: guard }
    }

    /// The calling thread's directory, if it could be made.
    fn own(&self) -> Option<PathBuf> {
        if !self.made {
            return None;
        }
        let i = rayon::current_thread_index().filter(|&i| i + 1 < self.slots.len()).unwrap_or(self.slots.len() - 1);
        self.slots[i]
            .get_or_init(|| {
                let d = self.root.join(i.to_string());
                let guard = gcompress::cleanup::register(&d);
                std::fs::create_dir(&d).ok().map(|_| (d, guard))
            })
            .as_ref()
            .map(|(d, _)| d.clone())
    }
}

impl Drop for TmpDirs {
    fn drop(&mut self) {
        for s in &self.slots {
            if let Some(Some((d, _))) = s.get() {
                let _ = std::fs::remove_dir(d);
            }
        }
        if self.made {
            let _ = std::fs::remove_dir(&self.root);
        }
    }
}

/// One line per contig of the genomes `ids`, in catalogue order.
fn list_contigs(ar: &Archive, ids: &[u32], out: &mut impl Write) -> Result<()> {
    use rayon::prelude::*;
    let mut by_pack: std::collections::BTreeMap<u32, Vec<u32>> = Default::default();
    for &id in ids {
        by_pack.entry(ar.catalog.genomes[id as usize].pack).or_default().push(id);
    }
    let packs: Vec<(u32, Vec<u32>)> = by_pack.into_iter().collect();
    let mut verbatim = 0usize;
    // a few packs per thread at a time, so the output is written in order without holding
    // the list for the whole archive
    for chunk in packs.chunks(4 * rayon::current_num_threads()) {
        let texts: Vec<(Vec<u8>, usize)> = chunk
            .par_iter()
            .map(|(pack, members)| -> Result<(Vec<u8>, usize)> {
                let index = ar.read_pack_index(*pack)?;
                let (mut text, mut verbatim) = (Vec::new(), 0);
                for &id in members {
                    let g = &ar.catalog.genomes[id as usize];
                    let Some(contigs) = index.contigs(g.index as usize)? else {
                        verbatim += 1;
                        continue;
                    };
                    for c in contigs {
                        text.extend_from_slice(g.accession.as_bytes());
                        text.push(b'\t');
                        text.extend_from_slice(c.name());
                        write!(text, "\t{}\t", c.len)?;
                        text.extend_from_slice(c.description());
                        text.push(b'\n');
                    }
                }
                Ok((text, verbatim))
            })
            .collect::<Result<_>>()?;
        for (text, n) in texts {
            out.write_all(&text)?;
            verbatim += n;
        }
    }
    out.flush()?;
    if verbatim > 0 {
        info!("{verbatim} genome(s) are stored verbatim (their files are not plain FASTA; CRLF line ends are one cause) and have no contigs to list.");
    }
    Ok(())
}

fn cmd_list(a: ListArgs) -> Result<()> {
    // for a few accessions, only those genomes are read from the catalogue; a stored table's
    // column needs the whole genome table. The ranks and the column of representatives are the
    // catalogue's under the names the archive gives them, which it has to be opened to know.
    let only = accessions_only(&a.sel)?;
    let part = only.is_some();
    let mut ar = open_archive_for(&a.archive, only, false)?;
    if part && a.columns.iter().any(|n| !FIXED_COLUMNS.iter().any(|c| c.0 == n.trim())) {
        let own = gcompress::table::ViewNames::of(&ar.catalog).columns();
        if a.columns.iter().any(|n| !own.iter().any(|c| c.0 == n.trim())) {
            ar = open_archive(&a.archive)?;
        }
    }
    let (ids, n_missing) = select(&ar, &a.sel, true)?;
    let ids_empty = ids.is_empty();
    // what was found is listed, as `extract` writes it, and the exit status tells of the rest
    if !ids_empty {
        list_genomes(&ar, &a, ids)?;
    }
    if n_missing > 0 {
        bail!("{n_missing} requested taxa or accessions not found in the archive");
    }
    if ids_empty {
        bail!("no genomes selected");
    }
    Ok(())
}

fn list_genomes(ar: &std::mem::ManuallyDrop<Arc<Archive>>, a: &ListArgs, ids: Vec<u32>) -> Result<()> {
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    if a.contigs {
        if !a.no_header {
            writeln!(out, "accession\tcontig\tlength\tdescription")?;
        }
        return list_contigs(ar, &ids, &mut out);
    }
    let names: Vec<String> = match (a.long, a.columns.is_empty()) {
        (true, _) => ["accession", "pack", "fasta_bytes", "contigs", "bases", "taxonomy"].map(String::from).to_vec(),
        (false, false) => a.columns.iter().map(|c| c.trim().to_string()).collect(),
        (false, true) => {
            for id in ids {
                writeln!(out, "{}", ar.catalog.genomes[id as usize].accession)?;
            }
            out.flush()?;
            return Ok(());
        }
    };
    // the tables are read only when a column of theirs is asked for
    let of_catalog = gcompress::table::ViewNames::of(&ar.catalog).columns();
    let catalog_only = names.iter().all(|n| of_catalog.iter().any(|c| c.0 == *n));
    let view = if catalog_only { GenomeView::catalog_only(Arc::clone(ar)) } else { GenomeView::new(Arc::clone(ar))? };
    let cols: Vec<ViewColumn> = names.iter().map(|n| view.find(n).ok_or_else(|| unknown_column(n, &view.closest(n)))).collect::<Result<_>>()?;
    view.preload(&cols)?;
    if !a.no_header {
        writeln!(out, "{}", names.join("\t"))?;
    }
    let mut line = String::new();
    let mut cell = String::new();
    for id in ids {
        line.clear();
        for (i, &c) in cols.iter().enumerate() {
            if i > 0 {
                line.push('\t');
            }
            cell.clear();
            view.write_text(id, c, &mut cell)?;
            push_tsv(&mut line, &cell);
        }
        line.push('\n');
        out.write_all(line.as_bytes())?;
    }
    out.flush()?;
    Ok(())
}

fn unknown_column(name: &str, near: &[String]) -> anyhow::Error {
    match near.is_empty() {
        true => anyhow::anyhow!("no column {name:?} (`gcompress table schema ARCHIVE genomes` lists them)"),
        false => anyhow::anyhow!("no column {name:?}; did you mean {}? (`gcompress table schema ARCHIVE genomes` lists them)", near.join(", ")),
    }
}

/// Append a value to a TSV line; a tab or line break in it becomes a space.
fn push_tsv(line: &mut String, v: &str) {
    if v.contains(['\t', '\n', '\r']) {
        line.extend(v.chars().map(|c| if matches!(c, '\t' | '\n' | '\r') { ' ' } else { c }));
    } else {
        line.push_str(v);
    }
}

/// Append a value to a CSV line, quoted when it needs to be.
#[cfg_attr(not(feature = "sql"), allow(dead_code))]
fn push_csv(line: &mut String, v: &str) {
    if v.contains([',', '"', '\n', '\r']) {
        line.push('"');
        line.push_str(&v.replace('"', "\"\""));
        line.push('"');
    } else {
        line.push_str(v);
    }
}

/// Where a command writes: a file, or stdout.
fn output(path: Option<&PathBuf>) -> Result<Box<dyn Write>> {
    if let Some(p) = path {
        check_not_archive(p)?;
    }
    Ok(match path {
        Some(p) => Box::new(std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(p).with_context(|| format!("creating {}", p.display()))?)),
        None => Box::new(std::io::BufWriter::with_capacity(1 << 20, std::io::stdout().lock())),
    })
}

fn find_table<'a>(ar: &'a Archive, name: &str) -> Result<&'a gcompress::table::TableEntry> {
    ar.catalog.tables.iter().find(|t| t.name == name).ok_or_else(|| match ar.catalog.tables.len() {
        0 => anyhow::anyhow!("the archive has no tables"),
        _ => anyhow::anyhow!("the archive has no table {name:?} (it has {})", ar.catalog.tables.iter().map(|t| t.name.as_str()).collect::<Vec<_>>().join(", ")),
    })
}

/// Whether two paths are one file, by any name or link.
fn same_file(a: &std::path::Path, b: &std::path::Path) -> bool {
    use std::os::unix::fs::MetadataExt;
    matches!((std::fs::metadata(a), std::fs::metadata(b)), (Ok(x), Ok(y)) if (x.dev(), x.ino()) == (y.dev(), y.ino()))
}

/// Refuse to write `path` over an archive: a list or a table is never meant to replace one.
fn check_not_archive(path: &std::path::Path) -> Result<()> {
    use std::io::Read;
    // only a regular file is opened: a named pipe would wait for its writer
    if std::fs::metadata(path).is_ok_and(|m| m.is_file()) {
        let mut head = [0u8; 8];
        if std::fs::File::open(path).and_then(|mut f| f.read_exact(&mut head)).is_ok() && &head == gcompress::archive::SUPER_MAGIC {
            bail!("{} is a gCompress archive; it is not overwritten", path.display());
        }
    }
    Ok(())
}

/// The header of the list `genes add --refused` writes.
const REFUSED_HEADER: &str = "accession\treason\n";
/// The header of the list `--damaged` writes.
const DAMAGED_HEADER: &str = "accession\tpack\tlost\tproblem\n";

/// Check, before the work, that the list `option` names can be written and replaces nothing but
/// an earlier list of its kind, which starts with `header`.
fn check_list_output(option: &str, what: &str, header: &str, path: &std::path::Path) -> Result<()> {
    use std::io::Read;
    match std::fs::metadata(path) {
        Ok(m) if m.is_file() => {
            let mut head = Vec::new();
            std::fs::File::open(path).and_then(|f| f.take(header.len() as u64).read_to_end(&mut head)).with_context(|| format!("{option} {}", path.display()))?;
            if !head.is_empty() && head != header.as_bytes() {
                bail!("{option}: {} exists and is not a list of {what} genomes; it is not overwritten", path.display());
            }
            Ok(())
        }
        Ok(m) if m.is_dir() => bail!("{option}: {} is a directory", path.display()),
        // a pipe or a device
        Ok(_) => Ok(()),
        Err(_) => check_writable_output(path, None).with_context(|| option.to_string()),
    }
}

/// A genome's id, and what is lost: `None` for its sequence, or a gene set's place.
type Lost = (u32, Option<usize>);

/// What a run past the damage of an archive could not read.
#[derive(Default)]
struct Losses {
    /// with the pack and the problem
    lost: std::sync::Mutex<BTreeMap<Lost, (u32, String)>>,
}

impl Losses {
    /// Genomes `ids` of `pack` are lost, or their genes in set `set`. The first problem noted
    /// for a genome stays.
    fn add(&self, pack: u32, ids: impl IntoIterator<Item = u32>, set: Option<usize>, problem: &str) {
        let mut lost = self.lost.lock().unwrap_or_else(|e| e.into_inner());
        for id in ids {
            lost.entry((id, set)).or_insert_with(|| (pack, problem.replace(['\n', '\t'], " ")));
        }
    }

    fn genomes(&self) -> usize {
        self.lost.lock().unwrap_or_else(|e| e.into_inner()).keys().filter(|k| k.1.is_none()).count()
    }

    /// Log each problem with its genomes, write them all to `file`, and say in one line what
    /// is lost; `None` if nothing is.
    fn report(&self, ar: &Archive, file: Option<&std::path::Path>) -> Result<Option<String>> {
        const SHOWN: usize = 50;
        let lost = self.lost.lock().unwrap_or_else(|e| e.into_inner());
        if lost.is_empty() {
            return Ok(None);
        }
        let cat = &ar.catalog;
        let what = |set: Option<usize>| set.map_or_else(|| "genome".to_string(), |s| format!("genes {}", cat.gene_sets[s].name));
        let mut by: BTreeMap<(u32, Option<usize>, &str), Vec<u32>> = BTreeMap::new();
        for (&(id, set), (pack, problem)) in lost.iter() {
            by.entry((*pack, set, problem)).or_default().push(id);
        }
        for ((pack, set, problem), ids) in by.iter().take(SHOWN) {
            let first: Vec<&str> = ids.iter().take(5).map(|&i| cat.genomes[i as usize].accession.as_str()).collect();
            error!("Pack {pack}: {problem}. Lost: {}{} ({}{}).", if set.is_some() { "the genes of " } else { "" }, plural(ids.len() as u64, "genome", "genomes"), first.join(", "), if ids.len() > 5 { ", ..." } else { "" });
        }
        if by.len() > SHOWN {
            error!("... and {} more problems{}.", commas((by.len() - SHOWN) as u64), if file.is_none() { " (--damaged FILE lists every genome)" } else { "" });
        }
        if let Some(p) = file {
            let mut out = std::io::BufWriter::new(std::fs::File::create(p).with_context(|| format!("creating {}", p.display()))?);
            out.write_all(DAMAGED_HEADER.as_bytes())?;
            for (&(id, set), (pack, problem)) in lost.iter() {
                writeln!(out, "{}\t{pack}\t{}\t{problem}", cat.genomes[id as usize].accession, what(set))?;
            }
            out.flush().with_context(|| format!("writing {}", p.display()))?;
            info!("Wrote the genomes that are lost to {}.", p.display());
        }
        let genomes = lost.keys().filter(|k| k.1.is_none()).count();
        let genes: std::collections::BTreeSet<u32> = lost.keys().filter(|k| k.1.is_some()).map(|k| k.0).collect();
        let mut parts = Vec::new();
        if genomes > 0 {
            let packs: std::collections::BTreeSet<u32> = lost.iter().filter(|(k, _)| k.1.is_none()).map(|(_, v)| v.0).collect();
            parts.push(format!("{} in {} cannot be read", plural(genomes as u64, "genome", "genomes"), plural(packs.len() as u64, "pack", "packs")));
        }
        if !genes.is_empty() {
            parts.push(format!("the genes of {} cannot be read", plural(genes.len() as u64, "genome", "genomes")));
        }
        Ok(Some(parts.join(", and ")))
    }
}

/// Check, before any long work, that `path` can be written: with `force` given, that it does
/// not exist unless `force` is true; and that its directory exists and takes a new file.
fn check_writable_output(path: &std::path::Path, force: Option<bool>) -> Result<()> {
    if force == Some(false) && path.exists() {
        bail!("{} already exists; use --force to replace it", path.display());
    }
    let dir = match path.parent() {
        Some(d) if !d.as_os_str().is_empty() => d,
        _ => std::path::Path::new("."),
    };
    if !dir.is_dir() {
        bail!("cannot write {}: directory {} does not exist", path.display(), dir.display());
    }
    let probe = dir.join(format!(".gcompress-probe.{}", std::process::id()));
    std::fs::OpenOptions::new().write(true).create_new(true).open(&probe).with_context(|| format!("cannot write {}: directory {} does not take new files", path.display(), dir.display()))?;
    let _ = std::fs::remove_file(&probe);
    Ok(())
}

fn check_pack_options(min: u64, max: u64) -> Result<()> {
    if max == 0 {
        bail!("--max-pack-bases must be at least 1");
    }
    if min > max {
        bail!("--min-pack-bases ({min}) is larger than --max-pack-bases ({max})");
    }
    Ok(())
}

/// Read the genes table of `--genes SET=FILE` and check, before a build or an append writes
/// anything, what can be checked without the genomes: the set's name, that `held` holds every
/// accession, that the files can be opened, and that an existing set takes these genes.
/// Check the genes of the first row of a genes table against its genome, which `fasta` gives:
/// the wrong `--gene-profile` fails for every genome, and is then told before anything is
/// encoded rather than after.
fn check_first_genes(set: &str, rows: &[gcompress::genes::GeneRow], profile: &str, scores: bool, fasta: &dyn Fn(&str) -> Result<Vec<u8>>) -> Result<()> {
    let Some(first) = rows.first() else { return Ok(()) };
    let data = fasta(gcompress::catalog::normalize_accession(&first.accession))?;
    gcompress::archive::check_genes_of(&data, first, gcompress::genes::profile_by_name(profile)?, scores).with_context(|| format!("--genes {set}"))
}

fn read_genes_arg(set: &str, file: &std::path::Path, profile: &str, scores: bool, held: &dyn Fn(&str) -> bool, cat: Option<&gcompress::catalog::Catalog>) -> Result<Vec<gcompress::genes::GeneRow>> {
    use gcompress::genes::{check_set_name, profile_by_name, profile_name, read_genes_table, PROFILE_PRODIGAL};
    check_set_name(set).with_context(|| format!("--genes {set}"))?;
    if scores && profile_by_name(profile)? != PROFILE_PRODIGAL {
        bail!("--gene-scores applies to Prodigal's GFF files; other profiles keep every attribute");
    }
    let rows = read_genes_table(file)?;
    // also in --dry-run, and before the genomes are encoded: a genome listed twice, or one
    // that is not among the genomes
    gcompress::genes::check_gene_rows(&rows, held).with_context(|| format!("--genes {set}: {}", file.display()))?;
    let files: Vec<(&str, &str)> = rows.iter().flat_map(|r| std::iter::once(&r.gff).chain(r.fna.iter()).chain(r.faa.iter()).chain(r.rna.iter()).map(|f| (r.accession.as_str(), f.as_str()))).collect();
    info!("Checking that the {} gene files of set {set} can be read.", commas(files.len() as u64));
    gcompress::plan::check_files("Checking gene files", &files).with_context(|| format!("--genes {set}"))?;
    if let Some(s) = cat.and_then(|c| c.gene_sets.iter().find(|s| s.name == set)) {
        if s.profile != profile_by_name(profile)? {
            let holds = profile_name(s.profile);
            bail!("--genes {set}: gene set {set} holds {holds} genes, not {profile}: add {holds} genes with --gene-profile {holds}, or others to a set of their own");
        }
        if scores && !s.scores {
            bail!("--genes {set}: gene set {set} was created without scores; --gene-scores applies only when a set is created");
        }
        let located = s.locate();
        let index = cat.map(|c| c.accession_index()).unwrap_or_default();
        if let Some(r) = rows.iter().find(|r| index.get(gcompress::catalog::normalize_accession(&r.accession)).is_some_and(|&id| {
            let g = &cat.unwrap().genomes[id as usize];
            located.contains_key(&(g.pack, g.index))
        })) {
            bail!("--genes {set}: {} already has genes in set {set}; `gcompress genes add --replace` replaces them", r.accession);
        }
    }
    Ok(rows)
}

/// Add the genes of `rows` to gene set `set` of `archive`, and log what was stored.
#[allow(clippy::too_many_arguments)]
fn add_genes_from(archive: &std::path::Path, set: &str, file: &std::path::Path, rows: &[gcompress::genes::GeneRow], scores: Option<bool>, replace: bool, refused_out: Option<&std::path::Path>, profile: u8, skip_refused: bool) -> Result<()> {
    use gcompress::archive::{add_genes, GeneAddOptions, GenesRefused, Refused};
    let t0 = Instant::now();
    info!("Checking and storing the genes of {} genomes in gene set {set}.", commas(rows.len() as u64));
    let opts = GeneAddOptions { set: set.to_string(), scores, replace, source: file_name(file), profile, skip_refused };
    let write_refused = |r: &[Refused]| -> Result<()> {
        // a list from an earlier run must not stand for this one
        if let Some(path) = refused_out.filter(|p| !r.is_empty() || p.is_file()) {
            let mut text = String::from(REFUSED_HEADER);
            for x in r {
                text.push_str(&format!("{}\t{}\n", x.accession, x.reason.replace(['\n', '\t'], " ")));
            }
            std::fs::write(path, text).with_context(|| format!("writing {}", path.display()))?;
            if !r.is_empty() {
                warn!("Wrote the {} refused genomes to {}.", commas(r.len() as u64), path.display());
            }
        }
        Ok(())
    };
    let s = match add_genes(archive, rows, &opts, max_memory()) {
        Ok(s) => s,
        Err(e) => {
            if let Some(r) = e.downcast_ref::<GenesRefused>() {
                write_refused(&r.0)?;
            }
            return Err(e);
        }
    };
    if !s.refused.is_empty() {
        let first: Vec<&str> = s.refused.iter().take(10).map(|r| r.accession.as_str()).collect();
        warn!("Skipped {} with refused genes: {}{}.", plural(s.refused.len() as u64, "genome", "genomes"), first.join(", "), if s.refused.len() > 10 { ", ..." } else { "" });
    }
    write_refused(&s.refused)?;
    report_genes_added(set, &s);
    info!("Archive {:.3} -> {:.3} GB in {:.1} s.", s.old_bytes as f64 / 1e9, s.archive_bytes as f64 / 1e9, t0.elapsed().as_secs_f64());
    Ok(())
}

/// Log what a gene set got.
fn report_genes_added(set: &str, s: &gcompress::archive::GeneAddSummary) {
    info!(
        "Stored {} genes of {} genomes in {}gene set {set} ({}): {} in {}, {:.2} bytes per gene.",
        commas(s.genes),
        commas(s.genomes as u64),
        if s.new_set { "new " } else { "" },
        match (s.profile, s.scores) {
            (gcompress::genes::PROFILE_PRODIGAL, true) => "Prodigal's GFF, with its scores",
            (gcompress::genes::PROFILE_PRODIGAL, false) => "Prodigal's GFF, without scores",
            (gcompress::gff::PROFILE_NCBI, _) => "NCBI's GFF",
            _ => "GFF",
        },
        scaled(s.blob_bytes, "B"),
        plural(s.blobs as u64, "gene blob", "gene blobs"),
        s.blob_bytes as f64 / s.genes.max(1) as f64
    );
    if s.fasta_records > 0 {
        info!("Rebuilt {} of the {} gene, protein and transcript FASTA records given exactly by rule; {} have a stored correction.", commas(s.fasta_records - s.fasta_fixed), commas(s.fasta_records), commas(s.fasta_fixed));
    }
    if !s.fasta_mismatched.is_empty() {
        let m = &s.fasta_mismatched;
        warn!(
            "Most sequences in the gene or protein FASTA of {} are not those of its genes: {}{}. Are they files of another genome? They are stored as given, as corrections.",
            plural(m.len() as u64, "genome", "genomes"),
            m.iter().take(10).map(|a| a.as_str()).collect::<Vec<_>>().join(", "),
            if m.len() > 10 { ", ..." } else { "" }
        );
    }
    for (why, n) in &s.caller_differences {
        warn!("{}: {why}. The proteins gCompress writes follow NCBI's table and Prodigal 2.6.3, so they can differ from the caller's protein FASTA.", plural(*n, "genome", "genomes"));
    }
    if s.replaced > 0 {
        info!("Replaced the genes of {} genomes; the old ones are unused until `gcompress compact`.", commas(s.replaced as u64));
    }
}

fn cmd_genes_add(a: GenesAddArgs) -> Result<()> {
    gcompress::genes::check_set_name(&a.set)?;
    if let Some(p) = &a.refused {
        check_list_output("--refused", "refused", REFUSED_HEADER, p)?;
    }
    let rows = gcompress::genes::read_genes_table(&a.genes)?;
    info!("Read {} genomes from {}.", commas(rows.len() as u64), a.genes.display());
    // the archive has a column `genes` from now on; what is wrong with the archive is told below
    if let Ok(ar) = Archive::open_quiet(&a.archive) {
        let cat = &ar.catalog;
        say_renamed(Some(cat), &cat.tables, &with_gene_set(&cat.gene_sets, Some(&a.set)), &gcompress::table::ViewNames::of(cat), &[]);
    }
    add_genes_from(&a.archive, &a.set, &a.genes, &rows, a.gene_scores.then_some(true), a.replace, a.refused.as_deref(), gcompress::genes::profile_by_name(&a.profile)?, a.skip_refused)
}

fn cmd_genes_drop(a: GenesDropArgs) -> Result<()> {
    let accs = match &a.list {
        Some(f) => Some(read_accessions(f)?).filter(|l| !l.is_empty()).map(Some).with_context(|| format!("--list: {} lists no accessions", f.display()))?,
        None => None,
    };
    let n = gcompress::archive::drop_genes(&a.archive, &a.set, accs.as_deref())?;
    match accs {
        Some(_) => info!("Dropped the genes of {} genomes from gene set {}; their space is unused until `gcompress compact`.", commas(n), a.set),
        None => info!("Dropped gene set {} ({} genomes); its space is unused until `gcompress compact`.", a.set, commas(n)),
    }
    Ok(())
}

fn cmd_table_add(a: TableAddArgs) -> Result<()> {
    use gcompress::archive::{append_archive, AppendOptions};
    let t0 = Instant::now();
    gcompress::table::check_table_name(&a.name)?;
    let ar = open_to_change(&a.archive)?;
    let existing = ar.catalog.tables.iter().find(|t| t.name == a.name).cloned();
    if existing.is_some() && !a.replace && !a.merge {
        bail!("the archive already has a table {}; use --replace or --merge", a.name);
    }
    let merge_into = match (&existing, a.merge) {
        (Some(e), true) => {
            info!("Reading table {} from the archive to merge into.", e.name);
            let t = gcompress::table::LoadedTable::load(&ar, e)?;
            Some(RawTable::from_loaded(&t)?)
        }
        _ => None,
    };
    let known: HashMap<&str, u64> = ar.catalog.genomes.iter().enumerate().map(|(i, g)| (g.accession.as_str(), i as u64)).collect();
    let mut t = read_table(&a.name, &a.files, a.key.as_deref(), &a.types, &a.nulls, merge_into, &|x| known.get(x).copied())?;
    if let (Some(e), true) = (&existing, a.merge) {
        t.entry.source = format!("{}; merged {}", e.source, t.entry.source);
    }
    {
        let cat = &ar.catalog;
        let after: Vec<_> = cat.tables.iter().filter(|o| o.name != a.name).chain([&t.entry]).cloned().collect();
        say_renamed(Some(cat), &after, &cat.gene_sets, &gcompress::table::ViewNames::of(cat), &[&a.name]);
    }
    let verb = match (&existing, a.merge) {
        (None, _) => "add",
        (Some(_), true) => "merge",
        (Some(_), false) => "replace",
    };
    let params = format!("table {verb} {}", a.name);
    let s = append_archive(&a.archive, &[], &[], &[], &BuildOptions { params, ..Default::default() }, &AppendOptions { tables: vec![t], base: Some(ar.state), ..Default::default() })?;
    info!("Stored table {} in {}: {:.3} -> {:.3} GB in {:.1} s.", a.name, a.archive.display(), s.old_bytes as f64 / 1e9, s.build.archive_bytes as f64 / 1e9, t0.elapsed().as_secs_f64());
    if existing.is_some() {
        info!("The table it replaces is still in the file, unused; `gcompress compact` reclaims the space.");
    }
    Ok(())
}

fn cmd_table_drop(a: TableDropArgs) -> Result<()> {
    use gcompress::archive::{append_archive, AppendOptions};
    let ar = open_to_change(&a.archive)?;
    find_table(&ar, &a.name)?;
    let params = format!("table drop {}", a.name);
    append_archive(&a.archive, &[], &[], &[], &BuildOptions { params, ..Default::default() }, &AppendOptions { drop_tables: vec![a.name.clone()], base: Some(ar.state), ..Default::default() })?;
    info!("Dropped table {} from {}; its space is unused until `gcompress compact`.", a.name, a.archive.display());
    Ok(())
}

fn cmd_table_export(a: TableExportArgs) -> Result<()> {
    let ar = open_archive(&a.archive)?;
    let t = gcompress::table::LoadedTable::load(&ar, find_table(&ar, &a.name)?)?;
    let idx: Vec<usize> = if a.columns.is_empty() {
        (0..t.n_columns()).collect()
    } else {
        a.columns.iter().map(|c| t.position(c.trim()).ok_or_else(|| unknown_column(c, &gcompress::table::closest(c, t.names().iter().map(|s| s.as_str()))))).collect::<Result<_>>()?
    };
    if let Some(o) = a.output.as_ref().filter(|o| same_file(o, &a.archive)) {
        // creating the file would empty the archive
        bail!("the output {} is the archive itself", o.display());
    }
    t.preload(&idx)?;
    let cols: Vec<&gcompress::table::Column> = idx.iter().map(|&i| t.column(i)).collect::<Result<_>>()?;
    let mut out = output(a.output.as_ref())?;
    if !a.no_header {
        let mut head = String::new();
        for (k, &i) in idx.iter().enumerate() {
            if k > 0 {
                head.push('\t');
            }
            push_tsv(&mut head, t.column_name(i));
        }
        writeln!(out, "{head}")?;
    }
    // rows are formatted in parallel, a batch of chunks at a time, and written in order; the
    // rows of genomes an append removed are left out
    use rayon::prelude::*;
    const CHUNK: usize = 4096;
    for batch in t.live_rows().chunks(CHUNK).collect::<Vec<_>>().chunks(rayon::current_num_threads() * 4) {
        let texts: Vec<String> = batch
            .par_iter()
            .map(|rows| {
                let (mut text, mut cell) = (String::new(), String::new());
                for r in rows.iter().map(|&r| r as usize) {
                    for (k, c) in cols.iter().enumerate() {
                        if k > 0 {
                            text.push('\t');
                        }
                        cell.clear();
                        c.write_text(r, &mut cell);
                        push_tsv(&mut text, &cell);
                    }
                    text.push('\n');
                }
                text
            })
            .collect();
        for text in &texts {
            out.write_all(text.as_bytes())?;
        }
    }
    out.flush()?;
    Ok(())
}

fn cmd_table_schema(a: TableSchemaArgs) -> Result<()> {
    let ar = open_archive(&a.archive)?;
    let mut out = output(None)?;
    let c = &ar.catalog;
    match a.name.as_deref() {
        None => {
            writeln!(out, "table\trows\tcolumns\tbytes\tadded\tsource")?;
            for t in &c.tables {
                writeln!(out, "{}\t{}\t{}\t{}\t{}\t{}", t.name, t.rows, t.columns.len(), t.len, t.added, t.source)?;
            }
        }
        Some(gcompress::table::GENOMES) => {
            // every column of `genomes`: from the catalogue's directory alone, unless asked to summarise
            let cols = gcompress::table::view_columns(&c.tables, &c.gene_sets, &gcompress::table::ViewNames::of(c));
            let view = if a.summary { Some(GenomeView::new(Arc::clone(&ar))?) } else { None };
            let mut summaries = std::collections::HashMap::new();
            if let Some(v) = &view {
                use rayon::prelude::*;
                let table_cols: Vec<(usize, usize)> = cols.iter().filter_map(|c| if let ViewColumn::Table(t, i) = c.1 { Some((t, i)) } else { None }).collect();
                summaries = table_cols.par_iter().map(|&(t, i)| Ok(((t, i), gcompress::table::summarise(&v.tables[t].decode_column(i)?)))).collect::<Result<_>>()?;
            }
            writeln!(out, "column\ttype\tfrom{}", if a.summary { "\tsummary" } else { "" })?;
            for (name, col) in &cols {
                let (ty, from) = match col {
                    ViewColumn::Catalog(CatColumn::Accession | CatColumn::Md5 | CatColumn::Taxonomy | CatColumn::Rank(_) | CatColumn::Level(_)) => ("text".to_string(), "catalogue".to_string()),
                    ViewColumn::Catalog(CatColumn::Verbatim | CatColumn::Representative) => ("boolean".to_string(), "catalogue".to_string()),
                    ViewColumn::Catalog(_) => ("integer".to_string(), "catalogue".to_string()),
                    ViewColumn::Table(t, i) => (c.tables[*t].columns[*i].ty.name().to_string(), format!("table {}", c.tables[*t].name)),
                };
                let summary = match (&view, col) {
                    (Some(_), ViewColumn::Table(t, i)) => format!("\t{}", summaries[&(*t, *i)]),
                    (Some(_), _) => "\t".to_string(),
                    _ => String::new(),
                };
                let mut shown = String::new();
                push_tsv(&mut shown, name);
                writeln!(out, "{shown}\t{ty}\t{from}{summary}")?;
            }
        }
        Some(name) => {
            let e = find_table(&ar, name)?;
            let summaries: Option<Vec<String>> = if a.summary {
                use rayon::prelude::*;
                let t = gcompress::table::LoadedTable::load(&ar, e)?;
                // decoding and summarising a column together, so few are held at once
                Some((0..t.n_columns()).into_par_iter().with_max_len(1).map(|i| t.decode_column(i).map(|c| gcompress::table::summarise(&c))).collect::<Result<_>>()?)
            } else {
                None
            };
            writeln!(out, "column\ttype\tmissing{}", if a.summary { "\tsummary" } else { "" })?;
            for (i, col) in e.columns.iter().enumerate() {
                let summary = summaries.as_ref().map_or(String::new(), |s| format!("\t{}", s[i]));
                let mut name = String::new();
                push_tsv(&mut name, &col.name);
                writeln!(out, "{name}\t{}\t{}{summary}", col.ty.name(), col.nulls)?;
            }
        }
    }
    out.flush()?;
    Ok(())
}

#[cfg(feature = "sql")]
fn cmd_sql(a: SqlArgs) -> Result<()> {
    let ar = open_archive(&a.archive)?;
    let view = Arc::new(GenomeView::new(Arc::clone(&ar))?);
    let mut sql = gcompress::sql::Sql::open(view, None)?;
    sql.set_timeout(a.timeout);
    let out = std::cell::RefCell::new(output(None)?);
    let push = |line: &mut String, v: &str| {
        if a.csv {
            push_csv(line, v)
        } else {
            push_tsv(line, v)
        }
    };
    let sep = if a.csv { ',' } else { '\t' };
    let (mut line, mut cell) = (String::new(), String::new());
    let mut rows = 0u64;
    sql.query(
        &a.query,
        |names| {
            if !a.no_header {
                let mut line = String::new();
                for (i, n) in names.iter().enumerate() {
                    if i > 0 {
                        line.push(sep);
                    }
                    push(&mut line, n);
                }
                writeln!(out.borrow_mut(), "{line}")?;
            }
            Ok(())
        },
        |row| {
            rows += 1;
            line.clear();
            for i in 0..row.as_ref().column_count() {
                if i > 0 {
                    line.push(sep);
                }
                cell.clear();
                gcompress::sql::write_value(row.get_ref(i)?, &mut cell);
                push(&mut line, &cell);
            }
            line.push('\n');
            out.borrow_mut().write_all(line.as_bytes())?;
            Ok(())
        },
    )?;
    out.borrow_mut().flush()?;
    let hint = if rows == 0 { no_match_hint(&a.query, &ar) } else { String::new() };
    if !hint.is_empty() {
        warn!("The query returned no rows{hint}.");
    }
    Ok(())
}

#[cfg(not(feature = "sql"))]
fn cmd_sql(_: SqlArgs) -> Result<()> {
    bail!("this gcompress was built without SQL (the `sql` feature)")
}

fn cmd_taxa(a: TaxaArgs) -> Result<()> {
    let ar = open_archive(&a.archive)?;
    let (ids, n_missing) = select(&ar, &a.sel, true)?;
    let rank = gcompress::table::RankPick::of(&ar.catalog, a.rank.as_deref())?;
    let mut counts: BTreeMap<&str, (usize, std::collections::BTreeSet<u32>)> = BTreeMap::new();
    for &id in &ids {
        let g = &ar.catalog.genomes[id as usize];
        let t = &ar.catalog.taxa[g.taxon as usize];
        if let Some(r) = rank.name(t) {
            let e = counts.entry(r).or_default();
            e.0 += 1;
            e.1.insert(g.pack);
        }
    }
    if counts.is_empty() && !ids.is_empty() {
        warn!("None of the {} has a name at that rank.", plural(ids.len() as u64, "genome selected", "genomes selected"));
    }
    if !ids.is_empty() {
        let mut out = std::io::BufWriter::new(std::io::stdout().lock());
        writeln!(out, "taxon\tgenomes\tpacks")?;
        for (t, (n, p)) in counts {
            writeln!(out, "{t}\t{n}\t{}", p.len())?;
        }
        out.flush()?;
    }
    if n_missing > 0 {
        bail!("{n_missing} requested taxa or accessions not found in the archive");
    }
    if ids.is_empty() && !ar.catalog.genomes.is_empty() {
        bail!("no genomes selected");
    }
    Ok(())
}

/// A count with a decimal prefix: `scaled(133_428_376_064, "B")` is `133.43 GB`.
fn scaled(n: u64, unit: &str) -> String {
    const PREFIX: [&str; 5] = ["", "k", "M", "G", "T"];
    let (mut v, mut k) = (n as f64, 0);
    while v >= 1000.0 && k + 1 < PREFIX.len() {
        v /= 1000.0;
        k += 1;
    }
    match k {
        0 => format!("{n} {unit}"),
        _ => format!("{v:.2} {}{unit}", PREFIX[k]),
    }
}

/// `text` with the inside of every `{ .. }` replaced by an ellipsis.
fn elide_braces(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut depth = 0usize;
    for c in text.chars() {
        match c {
            '{' => {
                if depth == 0 {
                    out.push_str("{…}");
                }
                depth += 1;
            }
            '}' if depth > 0 => depth -= 1,
            _ if depth == 0 => out.push(c),
            _ => {}
        }
    }
    out
}

fn plural(n: u64, one: &str, many: &str) -> String {
    format!("{} {}", commas(n), if n == 1 { one } else { many })
}

/// One screen about an archive, from the catalogue alone (no pack is read).
/// The steps recorded in a catalogue's parameters: the build, then each append, change of a
/// gene set, subset and compact ("build params | append <time>: ... | subset <time>: ...").
fn param_steps(params: &str) -> Vec<(&'static str, &str)> {
    const STEPS: [(&str, &str); 4] = [(" | append ", "Append"), (" | genes ", "Gene set"), (" | subset ", "Subset"), (" | compact ", "Compact")];
    let mut out = Vec::new();
    let (mut label, mut rest) = ("Build", params);
    while let Some((at, skip, next)) = STEPS.iter().filter_map(|(sep, l)| rest.find(sep).map(|at| (at, sep.len(), *l))).min() {
        out.push((label, &rest[..at]));
        (label, rest) = (next, &rest[at + skip..]);
    }
    out.push((label, rest));
    out
}

fn cmd_info(a: InfoArgs) -> Result<()> {
    use std::collections::HashSet;
    // how many of a rank written with a prefix are told: "3 genera"
    const PLURALS: [(&str, &str, &str); 7] =
        [("d", "domain", "domains"), ("p", "phylum", "phyla"), ("c", "class", "classes"), ("o", "order", "orders"), ("f", "family", "families"), ("g", "genus", "genera"), ("s", "species", "species")];
    let ar = Archive::open_quiet(&a.archive)?;
    let c = &ar.catalog;
    let np = c.packs.len();

    // genomes still in the catalogue, per pack and per lineage
    let mut live = vec![0u64; np];
    let mut live_raw = vec![0u64; np];
    let mut lineage = vec![u32::MAX; np];
    let mut pooled = vec![false; np];
    let mut per_lineage = vec![0u64; c.taxa.len()];
    let (mut raw, mut bases, mut contigs, mut verbatim) = (0u64, 0u64, 0u64, 0u64);
    for g in &c.genomes {
        let p = g.pack as usize;
        live[p] += 1;
        live_raw[p] += g.raw_size;
        if lineage[p] == u32::MAX {
            lineage[p] = g.taxon;
        } else if lineage[p] != g.taxon {
            pooled[p] = true;
        }
        per_lineage[g.taxon as usize] += 1;
        raw += g.raw_size;
        bases += g.seq_len;
        contigs += u64::from(g.n_records);
        verbatim += u64::from(g.raw_mode);
    }
    let n_genomes = c.genomes.len() as u64;
    let representatives = c.genomes.iter().filter(|g| g.representative).count() as u64;

    // the names of each rank: by its place in the lineage where the archive names its ranks,
    // else by the prefix a name is written with, in the order the prefixes are met
    let view_names = gcompress::table::ViewNames::of(c);
    let mut rank_labels: Vec<String> = view_names.ranks.clone().unwrap_or_default();
    let mut names: Vec<HashSet<&str>> = rank_labels.iter().map(|_| HashSet::new()).collect();
    let mut domains: BTreeMap<&str, u64> = BTreeMap::new();
    let mut largest: Vec<(u64, &str)> = Vec::new();
    for (t, &n) in c.taxa.iter().zip(&per_lineage).filter(|(_, &n)| n > 0) {
        if t.is_empty() {
            *domains.entry("no taxonomy").or_default() += n;
            largest.push((n, "no taxonomy"));
            continue;
        }
        for (i, r) in t.split(';').map(str::trim).enumerate() {
            let bare = gcompress::table::bare_name(r);
            let k = match &view_names.ranks {
                Some(_) => Some(i).filter(|&i| i < names.len()),
                None if bare.len() < r.len() => {
                    let prefix = &r[..r.len() - bare.len() - 2];
                    Some(rank_labels.iter().position(|l| l == prefix).unwrap_or_else(|| {
                        rank_labels.push(prefix.to_string());
                        names.push(HashSet::new());
                        names.len() - 1
                    }))
                }
                None => None,
            };
            if let Some(k) = k.filter(|_| !bare.is_empty()) {
                names[k].insert(r);
            }
        }
        *domains.entry(gcompress::table::bare_name(t.split(';').next().unwrap_or("").trim())).or_default() += n;
        largest.push((n, t.rsplit(';').next().unwrap_or(t).trim()));
    }
    largest.sort_by(|x, y| y.0.cmp(&x.0).then(x.1.cmp(y.1)));

    // packs: one species or several; removed genomes leave space that only a rebuild reclaims
    #[derive(Default)]
    struct Class {
        packs: u64,
        genomes: u64,
        raw: u64,
        bytes: u64,
    }
    let mut class = [Class::default(), Class::default()];
    let mut with_ref = 0u64;
    let mut sizes: Vec<u64> = Vec::new();
    for (i, p) in c.packs.iter().enumerate() {
        if live[i] == 0 {
            continue;
        }
        let k = &mut class[usize::from(pooled[i])];
        k.packs += 1;
        k.genomes += live[i];
        k.raw += live_raw[i];
        k.bytes += p.len;
        with_ref += u64::from(p.ref_pack.is_some());
        sizes.push(p.len);
    }
    sizes.sort_unstable();
    let removed = c.packs.iter().map(|p| u64::from(p.n_genomes)).sum::<u64>().saturating_sub(n_genomes);
    let space = Unused::of(&ar);
    let unused = space.bytes();
    let Unused { empty, empty_bytes, ref_only, ref_only_bytes, partial, partial_bytes, old_catalogs } = space;

    let mut o = std::io::BufWriter::new(std::io::stdout().lock());
    const W: usize = 15;
    writeln!(o, "{:W$}{}", "Archive", a.archive.display())?;
    let created = timestamp::parse(&c.created).map_or_else(|| c.created.clone(), timestamp::utc_iso);
    writeln!(o, "{:W$}{created}, by {} (container v{}, catalogue v{})", "Created", c.tool_version, ar.format_version, c.version)?;
    // the codec's tuning constants are in `stats`; here they would bury the options that matter
    let params = without_dirs(&elide_braces(&timestamp::humanize(&c.params)));
    // changes made in place, each of which left the catalogue before it in the file
    let mut changes = 0u64;
    for (label, text) in param_steps(&params) {
        writeln!(o, "{:W$}{text}", label)?;
        changes = match label {
            // the genes of `build --genes` are written before the archive has its name, and
            // leave no catalogue behind
            "Gene set" if text.starts_with("build ") => changes,
            "Append" | "Gene set" => changes + 1,
            _ => 0,
        };
    }
    for (k, v) in &c.meta {
        writeln!(o, "{:W$}{k} = {v}", "Metadata")?;
    }
    writeln!(o)?;

    let by_domain: Vec<String> = domains.iter().map(|(d, n)| format!("{d} {}", commas(*n))).collect();
    match by_domain.len() {
        2..=4 => writeln!(o, "{:W$}{} ({})", "Genomes", commas(n_genomes), by_domain.join(", "))?,
        _ => writeln!(o, "{:W$}{}", "Genomes", commas(n_genomes))?,
    }
    let ranks: Vec<String> = rank_labels
        .iter()
        .zip(&names)
        .filter(|(_, s)| !s.is_empty())
        .map(|(label, s)| match (&view_names.ranks, PLURALS.iter().find(|p| p.0 == label)) {
            (None, Some((_, one, many))) => plural(s.len() as u64, one, many),
            (None, None) => format!("{} with {label}__", commas(s.len() as u64)),
            (Some(_), _) => format!("{label} {}", commas(s.len() as u64)),
        })
        .collect();
    match ranks.is_empty() {
        // lineages without a prefix or a named rank are counted whole; genomes without a taxonomy have none
        true => match c.taxa.iter().zip(&per_lineage).filter(|(t, &n)| n > 0 && !t.is_empty()).count() as u64 {
            0 if n_genomes > 0 => writeln!(o, "{:W$}none: no genome has a taxonomy", "Taxa")?,
            n => writeln!(o, "{:W$}{}", "Taxa", plural(n, "lineage", "lineages"))?,
        },
        false => writeln!(o, "{:W$}{}", "Taxa", ranks.join(", "))?,
    }
    if representatives > 0 {
        writeln!(o, "{:W$}{} (--representatives selects them)", "", plural(representatives, "representative genome", "representative genomes"))?;
    } else if c.marks_representatives {
        writeln!(o, "{:W$}no representative genomes: the archive marks them, and none of its genomes is one", "")?;
    }
    if largest.len() > 1 {
        let top: Vec<String> = largest.iter().take(3).map(|(n, t)| format!("{t} ({})", commas(*n))).collect();
        writeln!(o, "{:W$}{}", "Largest", top.join(", "))?;
    }
    writeln!(o, "{:W$}{} ({})", "Sequence", scaled(bases, "bp"), plural(contigs, "contig", "contigs"))?;
    writeln!(o, "{:W$}{}", "FASTA", scaled(raw, "B"))?;
    writeln!(
        o,
        "{:W$}{} ({:.1}x smaller, {:.3} bits per base, {} per genome)",
        "Archive",
        scaled(ar.file_len, "B"),
        raw as f64 / ar.file_len as f64,
        ar.file_len as f64 * 8.0 / bases.max(1) as f64,
        scaled(ar.file_len / n_genomes.max(1), "B")
    )?;
    if verbatim > 0 {
        writeln!(o, "{:W$}{} stored byte for byte (not plain nucleotide FASTA, or with CRLF line ends); not in the sequence and contig counts", "Verbatim", plural(verbatim, "genome", "genomes"))?;
    }
    for t in &c.tables {
        let added = timestamp::parse(&t.added).map_or_else(|| t.added.clone(), timestamp::utc_iso);
        writeln!(o, "{:W$}{}: {}, {}, {}; from {}, {added}", "Table", t.name, plural(t.rows, "row", "rows"), plural(t.columns.len() as u64, "column", "columns"), scaled(t.len, "B"), t.source)?;
    }
    for (s, (genomes, genes)) in c.gene_sets.iter().zip(gene_counts(c)) {
        let added = timestamp::parse(&s.added).map_or_else(|| s.added.clone(), timestamp::utc_iso);
        let bytes = s.stored_bytes();
        writeln!(
            o,
            "{:W$}{}: {} of {}, {}, {} ({:.2} bytes per gene), {}; from {}, {added}",
            "Genes",
            s.name,
            plural(genomes, "genome", "genomes"),
            commas(n_genomes),
            plural(genes, "gene", "genes"),
            scaled(bytes, "B"),
            bytes as f64 / genes.max(1) as f64,
            match (s.profile, s.scores) {
                (gcompress::genes::PROFILE_PRODIGAL, true) => "Prodigal's GFF, with its scores",
                (gcompress::genes::PROFILE_PRODIGAL, false) => "Prodigal's GFF, without scores",
                (gcompress::gff::PROFILE_NCBI, _) => "NCBI's GFF",
                _ => "GFF",
            },
            without_dirs(&s.source)
        )?;
    }
    writeln!(o)?;

    match sizes.len() {
        0 => writeln!(o, "{:W$}0", "Packs")?,
        n => writeln!(o, "{:W$}{} (median {}, largest {})", "Packs", commas(n as u64), scaled(sizes[n / 2], "B"), scaled(sizes[n - 1], "B"))?,
    }
    for (k, name) in class.iter().zip(["one lineage", "pooled"]).filter(|(k, _)| k.packs > 0) {
        writeln!(
            o,
            "  {name:<13}{}, {}, {} -> {} ({:.1}x)",
            plural(k.packs, "pack", "packs"),
            plural(k.genomes, "genome", "genomes"),
            scaled(k.raw, "B"),
            scaled(k.bytes, "B"),
            k.raw as f64 / k.bytes.max(1) as f64
        )?;
    }
    if with_ref > 0 {
        writeln!(o, "  {:<13}{} (each is decoded together with the pack it references)", "referencing", plural(with_ref, "pack", "packs"))?;
    }
    writeln!(o)?;

    match unused {
        0 => writeln!(o, "{:W$}none", "Unused")?,
        _ => writeln!(
            o,
            "{:W$}{}{} ({:.2}% of the archive); {}",
            "Unused",
            if partial_bytes > 0 { "about " } else { "" },
            scaled(unused, "B"),
            100.0 * unused as f64 / ar.file_len as f64,
            match (empty_bytes + old_catalogs, partial_bytes) {
                (0, _) => "only a rebuild reclaims it".to_string(),
                (c, 0) => format!("`gcompress compact` reclaims it ({})", scaled(c, "B")),
                (c, _) => format!("`gcompress compact` reclaims {}, a rebuild the rest", scaled(c, "B")),
            }
        )?,
    }
    if removed > 0 {
        writeln!(
            o,
            "  {:<13}{}: {} in {} left with none, about {} in {} that still hold others",
            "removed",
            plural(removed, "genome", "genomes"),
            scaled(empty_bytes, "B"),
            plural(empty, "pack", "packs"),
            scaled(partial_bytes, "B"),
            plural(partial, "pack", "packs")
        )?;
    }
    if ref_only > 0 {
        writeln!(o, "  {:<13}{} ({}) with no genomes left, kept because other packs reference them", "references", plural(ref_only, "pack", "packs"), scaled(ref_only_bytes, "B"))?;
    }
    if old_catalogs > 0 {
        let tables = match (c.params.contains("table "), c.params.contains("genes drop") || c.params.contains("genes replace")) {
            (true, true) => " and replaced or dropped tables and genes",
            (true, false) => " and replaced or dropped tables",
            (false, true) => " and replaced or dropped genes",
            (false, false) => "",
        };
        writeln!(o, "  {:<13}{} of earlier catalogues{tables}, from {}", "catalogues", scaled(old_catalogs, "B"), plural(changes, "change", "changes"))?;
    }
    if ar.trailing_bytes > 0 {
        writeln!(
            o,
            "{:W$}{} after the last complete footer (an append that is running or was interrupted); `gcompress repair` removes it",
            "Stale tail",
            scaled(ar.trailing_bytes, "B")
        )?;
    }
    o.flush()?;
    Ok(())
}

/// Space of an archive that holds nothing its catalogue lists.
struct Unused {
    /// Packs with no genome left that no pack references.
    empty: u64,
    empty_bytes: u64,
    /// Packs with no genome left that others reference: not counted as unused.
    ref_only: u64,
    ref_only_bytes: u64,
    /// Packs some of whose genomes were removed, and those genomes' share of them by FASTA size:
    /// an estimate.
    partial: u64,
    partial_bytes: u64,
    /// Earlier catalogues, and tables and genes since replaced or dropped.
    old_catalogs: u64,
}

impl Unused {
    fn of(ar: &Archive) -> Unused {
        use gcompress::archive::{FOOTER_LEN, SUPERBLOCK_LEN};
        let c = &ar.catalog;
        let mut live = vec![(0u64, 0u64); c.packs.len()];
        for g in &c.genomes {
            let l = &mut live[g.pack as usize];
            *l = (l.0 + 1, l.1 + g.raw_size);
        }
        let mut needed = vec![false; c.packs.len()];
        for (p, l) in c.packs.iter().zip(&live) {
            if let (true, Some(r)) = (l.0 > 0, p.ref_pack) {
                needed[r as usize] = true;
            }
        }
        let listed: u64 = c.packs.iter().map(|p| p.len).sum::<u64>() + c.tables.iter().map(|t| t.len).sum::<u64>() + c.gene_sets.iter().map(|s| s.stored_bytes()).sum::<u64>();
        let old_catalogs = ar.file_len.saturating_sub(SUPERBLOCK_LEN + listed + ar.catalog_bytes + FOOTER_LEN);
        let mut u = Unused { empty: 0, empty_bytes: 0, ref_only: 0, ref_only_bytes: 0, partial: 0, partial_bytes: 0, old_catalogs };
        for ((p, &(genomes, raw)), needed) in c.packs.iter().zip(&live).zip(needed) {
            match genomes {
                0 if needed => (u.ref_only, u.ref_only_bytes) = (u.ref_only + 1, u.ref_only_bytes + p.len),
                0 => (u.empty, u.empty_bytes) = (u.empty + 1, u.empty_bytes + p.len),
                n if n < u64::from(p.n_genomes) => {
                    u.partial += 1;
                    u.partial_bytes += (p.len as f64 * (1.0 - raw as f64 / p.raw_bytes.max(1) as f64)).max(0.0) as u64;
                }
                _ => {}
            }
        }
        u
    }

    fn bytes(&self) -> u64 {
        self.empty_bytes + self.partial_bytes + self.old_catalogs
    }
}

/// Genomes and genes of each gene set. Genomes that `append` removed keep their entries (a
/// restore brings their genes back) but are not counted.
fn gene_counts(c: &gcompress::catalog::Catalog) -> Vec<(u64, u64)> {
    if c.gene_sets.is_empty() {
        return Vec::new();
    }
    let listed: std::collections::HashSet<(u32, u32)> = c.genomes.iter().map(|g| (g.pack, g.index)).collect();
    let count = |s: &gcompress::genes::GeneSet| {
        let live = s.blobs.iter().flat_map(|b| b.live.iter().map(move |l| ((b.pack, l.index), l.genes))).filter(|(k, _)| listed.contains(k));
        live.fold((0, 0), |(genomes, genes), (_, n)| (genomes + 1, genes + n as u64))
    };
    c.gene_sets.iter().map(count).collect()
}

fn cmd_stats(a: StatsArgs) -> Result<()> {
    let ar = open_archive(&a.archive)?;
    let c = &ar.catalog;
    if a.packs {
        let mut out = std::io::BufWriter::new(std::io::stdout().lock());
        writeln!(out, "pack\tgenomes\tfasta_bytes\tarchive_bytes\tref_pack")?;
        for (i, p) in c.packs.iter().enumerate() {
            let r = p.ref_pack.map(|r| r.to_string()).unwrap_or_else(|| "-".into());
            writeln!(out, "{i}\t{}\t{}\t{}\t{r}", p.n_genomes, p.raw_bytes, p.len)?;
        }
        out.flush()?;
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
    let mut o: Vec<u8> = Vec::new();
    writeln!(o, "archive\t{}", a.archive.display())?;
    writeln!(o, "tool\t{}", c.tool_version)?;
    writeln!(o, "params\t{}", without_dirs(&c.params))?;
    for (k, v) in &c.meta {
        writeln!(o, "meta.{k}\t{v}")?;
    }
    writeln!(o, "genomes\t{}", c.genomes.len())?;
    writeln!(o, "genomes_verbatim\t{}", c.genomes.iter().filter(|g| g.raw_mode).count())?;
    writeln!(o, "taxa\t{}", c.taxa.len())?;
    writeln!(o, "packs\t{}", c.packs.len())?;
    writeln!(o, "fasta_bytes\t{raw}")?;
    writeln!(o, "sequence_bases\t{bases}")?;
    writeln!(o, "archive_bytes\t{}", ar.file_len)?;
    writeln!(o, "ratio\t{:.2}", raw as f64 / ar.file_len as f64)?;
    writeln!(o, "bits_per_base\t{:.4}", ar.file_len as f64 * 8.0 / bases.max(1) as f64)?;
    writeln!(o, "bytes_per_genome\t{:.0}", ar.file_len as f64 / c.genomes.len().max(1) as f64)?;
    writeln!(o, "tables\t{}", c.tables.len())?;
    writeln!(o, "table_bytes\t{}", c.tables.iter().map(|t| t.len).sum::<u64>())?;
    writeln!(o, "gene_sets\t{}", c.gene_sets.len())?;
    writeln!(o, "genes\t{}", gene_counts(c).iter().map(|n| n.1).sum::<u64>())?;
    writeln!(o, "gene_bytes\t{}", c.gene_sets.iter().map(|s| s.stored_bytes()).sum::<u64>())?;
    writeln!(o, "unused_bytes\t{}", Unused::of(&ar).bytes())?;
    writeln!(o, "trailing_bytes\t{}", ar.trailing_bytes)?;
    for i in 0..STREAM_NAMES.len() {
        writeln!(o, "stream_{}\t{}\t{}", STREAM_NAMES[i], sraw[i], scomp[i])?;
    }
    let mut out = std::io::stdout().lock();
    out.write_all(&o)?;
    out.flush()?;
    Ok(())
}

fn cmd_verify(a: VerifyArgs) -> Result<()> {
    let t0 = Instant::now();
    if let Some(p) = &a.damaged {
        check_list_output("--damaged", "damaged", DAMAGED_HEADER, p)?;
    }
    let ar = open_archive(&a.archive)?;
    let cat = &ar.catalog;
    // damage is collected, and reported once everything has been checked (review U15)
    let losses = Losses::default();
    let mut bad_tables = Vec::new();
    if !cat.tables.is_empty() {
        for (name, e) in ar.damaged_tables(!a.quick) {
            error!("Table {name}: {e:#}.");
            bad_tables.push(name);
        }
        if bad_tables.is_empty() {
            let bytes = cat.tables.iter().map(|t| t.len).sum();
            info!("Tables: {} ({}) match their checksums{}.", cat.tables.len(), scaled(bytes, "B"), if a.quick { "" } else { ", decode, and have one row per accession" });
        }
    }
    let id_at = |pack: u32, index: u32| cat.genomes.binary_search_by_key(&(pack, index), |g| (g.pack, g.index)).ok().map(|i| i as u32);
    if !cat.gene_sets.is_empty() {
        let bad = ar.damaged_gene_blobs(!a.quick);
        if bad.is_empty() {
            let blobs = || cat.gene_sets.iter().flat_map(|s| &s.blobs);
            info!("Gene blobs: {} ({}) match their checksums{}.", commas(blobs().count() as u64), scaled(blobs().map(|b| b.len).sum(), "B"), if a.quick { "" } else { " and the gene set directory" });
        }
        for (set, b, e) in bad {
            losses.add(b.pack, b.live.iter().filter_map(|l| id_at(b.pack, l.index)), Some(set), &format!("{e:#}"));
        }
    }
    let ids: Vec<u32> = (0..cat.genomes.len() as u32).collect();
    let bytes = AtomicU64::new(0);
    let gene_genomes = AtomicU64::new(0);
    let mut bad_packs = 0;
    if a.quick {
        info!("Checking the checksums of {} packs.", commas(cat.packs.len() as u64));
        let bad: BTreeMap<u32, String> = ar.damaged_packs().into_iter().map(|(p, e)| (p, format!("{e:#}"))).collect();
        bad_packs = bad.len();
        if !bad.is_empty() {
            for (i, g) in cat.genomes.iter().enumerate() {
                if let Some(e) = bad.get(&g.pack) {
                    losses.add(g.pack, [i as u32], None, e);
                } else if let Some(r) = cat.packs[g.pack as usize].ref_pack.filter(|r| bad.contains_key(r)) {
                    losses.add(g.pack, [i as u32], None, &format!("its reference pack {r} cannot be read: {}", bad[&r]));
                }
            }
            for (p, e) in bad.iter().filter(|(p, _)| !cat.genomes.iter().any(|g| g.pack == **p)) {
                error!("Pack {p}: {e}. It holds no genome that is listed.");
            }
        }
    } else {
        info!("Decoding {} genomes and checking their MD5s.", commas(ids.len() as u64));
        let progress = gcompress::progress::Progress::new("Verifying genomes", ids.len() as u64, gcompress::progress::Unit::Items);
        // genes are rebuilt from each genome and checked against their checksums
        let readers: Vec<gcompress::archive::GeneReader> = (0..cat.gene_sets.len()).map(|s| gcompress::archive::GeneReader::new(&ar, s, &ids)).collect::<Result<_>>()?;
        let damaged = |pack: u32, lost: &[u32], e: anyhow::Error| {
            progress.inc(lost.len() as u64);
            losses.add(pack, lost.iter().copied(), None, &format!("{e:#}"));
            Ok(())
        };
        ar.par_for_each_or(&ids, gcompress::archive::Each { verify: true, slow: !ar.catalog.gene_sets.is_empty(), prepare: Some(&|p| readers.iter().for_each(|r| r.prepare(p))), ..Default::default() }, damaged, |g, d| {
            bytes.fetch_add(d.len() as u64, Ordering::Relaxed);
            for r in &readers {
                match r.files(g, d, gcompress::genes::Want::ALL, true) {
                    Ok(Some(_)) => {
                        gene_genomes.fetch_add(1, Ordering::Relaxed);
                    }
                    Ok(None) => {}
                    Err(e) => losses.add(g.pack, id_at(g.pack, g.index), Some(r.set()), &gene_problem(&e, g)),
                }
            }
            progress.inc(1);
            Ok(())
        })?;
        drop(progress);
    }
    let el = t0.elapsed().as_secs_f64();
    let lost = losses.report(&ar, a.damaged.as_deref())?;
    let mut problems: Vec<String> = lost.into_iter().collect();
    if problems.is_empty() && bad_packs > 0 {
        problems.push(format!("{} with no listed genome", plural(bad_packs as u64, "damaged pack", "damaged packs")));
    }
    if !bad_tables.is_empty() {
        problems.push(format!("{} cannot be read ({})", plural(bad_tables.len() as u64, "table", "tables"), bad_tables.join(", ")));
    }
    if !problems.is_empty() {
        let intact = ids.len() - losses.genomes();
        bail!("the archive is damaged: {}. {} of {} genomes are intact{}", problems.join("; "), commas(intact as u64), commas(ids.len() as u64), if intact < ids.len() { " (`gcompress extract --keep-going` writes them)" } else { "" });
    }
    if a.quick {
        let bytes: u64 = cat.packs.iter().map(|p| p.len).sum();
        info!("OK (quick): {} packs ({:.3} GB) and the catalogue match their checksums; no genome was decoded. {:.2} s ({:.0} MB/s)", cat.packs.len(), bytes as f64 / 1e9, el, bytes as f64 / 1e6 / el);
        return Ok(());
    }
    let b = bytes.load(Ordering::Relaxed);
    info!("OK: {} genomes, {:.3} GB in {:.2} s ({:.0} MB/s).", commas(ids.len() as u64), b as f64 / 1e9, el, b as f64 / 1e6 / el);
    if !cat.gene_sets.is_empty() {
        info!("OK: the genes of {} genomes rebuilt and matching their checksums.", commas(gene_genomes.load(Ordering::Relaxed)));
    }
    Ok(())
}

/// Refuse to write `output` over an existing file without --force, or over the archive read.
fn check_output(archive: &std::path::Path, output: &std::path::Path, force: bool) -> Result<()> {
    if output.exists() {
        if std::fs::canonicalize(output)? == std::fs::canonicalize(archive)? {
            bail!("the output must be a different file from the archive it is made from");
        }
        if !force {
            bail!("{} already exists; use --force to replace it", output.display());
        }
    }
    check_writable_output(output, None)
}

fn cmd_subset(a: SubsetArgs) -> Result<()> {
    let t0 = Instant::now();
    let ar = open_archive(&a.archive)?;
    let (ids, n_missing) = select(&ar, &a.sel, false)?;
    if n_missing > 0 {
        bail!("{n_missing} requested taxa or accessions not found in the archive");
    }
    if ids.is_empty() {
        bail!("no genomes selected");
    }
    check_output(&a.archive, &a.output, a.force)?;
    let note = format!("subset {}: {} of {} genomes", timestamp::now_iso(), ids.len(), ar.catalog.genomes.len());
    info!("Copying the packs of {} genomes to {}.", commas(ids.len() as u64), a.output.display());
    let s = ar.copy_to(&ids, &a.output, &note, a.force)?;
    info!(
        "Wrote {} genomes in {} packs, {:.3} GB (of {:.3} GB) in {:.1} s{}.",
        s.genomes,
        s.packs,
        s.archive_bytes as f64 / 1e9,
        s.source_bytes as f64 / 1e9,
        t0.elapsed().as_secs_f64(),
        match s.unlisted_genomes {
            0 => String::new(),
            n => format!("; packs are copied whole, so the file also holds {} that were not selected and are not listed", plural(n, "genome", "genomes")),
        }
    );
    Ok(())
}

fn cmd_compact(a: CompactArgs) -> Result<()> {
    let t0 = Instant::now();
    let ar = open_archive(&a.archive)?;
    check_output(&a.archive, &a.output, a.force)?;
    let ids: Vec<u32> = (0..ar.catalog.genomes.len() as u32).collect();
    if ids.is_empty() {
        bail!("the archive lists no genomes");
    }
    let note = format!("compact {}", timestamp::now_iso());
    info!("Copying the packs in use to {}.", a.output.display());
    let s = ar.copy_to(&ids, &a.output, &note, a.force)?;
    info!(
        "Wrote {} genomes in {} packs ({} dropped): {:.3} GB -> {:.3} GB, {} reclaimed, in {:.1} s.",
        s.genomes,
        s.packs,
        plural(s.packs_dropped as u64, "pack", "packs"),
        s.source_bytes as f64 / 1e9,
        s.archive_bytes as f64 / 1e9,
        scaled(s.source_bytes.saturating_sub(s.archive_bytes), "B"),
        t0.elapsed().as_secs_f64()
    );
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
    info!("{} files, {} residues, {} header bytes, read in {:.1} s", paths.len(), res.len(), hdr, t0.elapsed().as_secs_f64());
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
            track_cost: true,
        };
        let (e, s) = match a.pieces {
            0 => gseq::encode_owned(res.clone(), &p, &glens, a.anchors)?,
            n => gseq::encode_pieces(res.clone(), &p, &glens, n, Vec::new())?,
        };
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
            writeln!(std::io::stdout(), "  single genome {gi}/{}: {:.3} s", glens.len(), t.elapsed().as_secs_f64())?;
        }
    }
    writeln!(std::io::stdout(), 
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
    )?;
    if let Some(s) = stats {
        let p = &s.parse;
        writeln!(std::io::stdout(), 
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
        )?;
        let parts: Vec<String> = gseq::COST_NAMES
            .iter()
            .zip(s.cost.iter())
            .filter(|(_, &c)| c > 0.0)
            .map(|(n, &c)| format!("{n}={:.0}KB", c / 8e3))
            .collect();
        writeln!(std::io::stdout(), "  cost: {}", parts.join(" "))?;
    }
    Ok(())
}

fn cmd_order(a: OrderArgs) -> Result<()> {
    use gcompress::order::{order_groups, order_lineages, sketch_fasta, OrderParams, Sketch};
    use rayon::prelude::*;
    use std::collections::BTreeMap;
    use std::sync::atomic::{AtomicU64, Ordering as AO};
    let t0 = Instant::now();
    // the output and the trees before the sketching, which takes long
    check_writable_output(&a.output, None)?;
    check_not_archive(&a.output)?;
    if let Some(p) = std::iter::once(&a.genomes).chain(&a.tree).find(|p| same_file(&a.output, p)) {
        bail!("the output is an input too: {}", p.display());
    }
    let mut leaf_rank: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    for t in &a.tree {
        let d = gcompress::archive::read_genome_file(&t.to_string_lossy()).with_context(|| format!("--tree {}", t.display()))?;
        for l in gcompress::order::newick_leaves(&d) {
            let n = leaf_rank.len();
            leaf_rank.entry(l).or_insert(n);
        }
    }
    info!("Reading genome table from file.");
    let genomes = gcompress::plan::read_genomes_tsv(&a.genomes)?;
    let p = OrderParams { k: a.k, scaled: a.scaled, leaf_max: a.leaf_max };
    p.check()?;
    // a group = the genomes with one taxonomy string (a species, where lineages end with one)
    let mut by_group: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for (i, g) in genomes.iter().enumerate() {
        by_group.entry(g.taxonomy.as_str()).or_default().push(i);
    }
    for v in by_group.values_mut() {
        v.sort_by(|&x, &y| genomes[x].accession.cmp(&genomes[y].accession));
    }
    let big = |v: &Vec<usize>| v.len() >= a.min_group && v.iter().map(|&i| genomes[i].est_bases).sum::<u64>() >= a.min_group_bases;
    let need: Vec<usize> = by_group.values().filter(|v| big(v)).flatten().copied().collect();
    info!(
        "{} genomes, {} groups with the same taxonomy; sketching the {} genomes in groups of >= {} genomes.",
        commas(genomes.len() as u64),
        commas(by_group.len() as u64),
        commas(need.len() as u64),
        a.min_group
    );
    let mut ordered: Vec<Vec<usize>> = by_group.values().cloned().collect();
    // Without a tree to place them, the groups are ordered by one genome of each: that of the
    // middle size, since the smallest may lack much and the largest hold more than its own.
    let by_lineage = a.tree.is_empty() && ordered.len() > 2;
    let middle = |v: &[usize]| {
        let mut v = v.to_vec();
        v.sort_by_key(|&i| genomes[i].est_bases);
        v[v.len() / 2]
    };
    let stand_in: Vec<usize> = if by_lineage { ordered.iter().map(|v| middle(v)).collect() } else { Vec::new() };
    let mut stand_in_sketch: Vec<Option<Sketch>> = vec![None; stand_in.len()];
    let others = if by_lineage { ordered.iter().filter(|v| !big(v)).count() } else { 0 };
    if others > 0 {
        info!("Also sketching one genome of each of the {} other groups, to order the groups.", commas(others as u64));
    }
    let bytes = AtomicU64::new(0);
    let progress = gcompress::progress::Progress::new("Sketching and ordering genomes", (need.len() + others) as u64, gcompress::progress::Unit::Items);
    let sketch = |i: usize| -> Result<Sketch> {
        let d = gcompress::archive::read_genome_file(&genomes[i].path)?;
        let s = sketch_fasta(&d, &p)?;
        let b = bytes.fetch_add(d.len() as u64, AO::Relaxed) + d.len() as u64;
        progress.set_detail(format!("{:.1} Gbp, {:.0} MB/s", b as f64 / 1e9, b as f64 / 1e6 / t0.elapsed().as_secs_f64()));
        progress.inc(1);
        Ok(s)
    };
    // Groups in batches, so that the sketches of a large collection (8 bytes a hash) need not all
    // be in memory: about 2 GB of them, or one group.
    const BATCH: u64 = 2_000_000_000;
    let sketch_bytes = |v: &Vec<usize>| 8 * v.iter().map(|&i| (genomes[i].est_bases / p.scaled).max(gcompress::order::MIN_HASHES)).sum::<u64>();
    let (mut sketching, mut ordering) = (0f64, 0f64);
    // groups not selected keep accession order (their genomes are not read)
    let selected: Vec<usize> = (0..ordered.len()).filter(|&k| big(&ordered[k])).collect();
    let mut done = 0;
    while done < selected.len() {
        let (mut end, mut size) = (done, 0);
        while end < selected.len() && (end == done || size + sketch_bytes(&ordered[selected[end]]) <= BATCH) {
            size += sketch_bytes(&ordered[selected[end]]);
            end += 1;
        }
        let batch = &selected[done..end];
        done = end;
        let t = Instant::now();
        let members: Vec<usize> = batch.iter().flat_map(|&k| &ordered[k]).copied().collect();
        let sk: Vec<Sketch> = members.par_iter().map(|&i| sketch(i)).collect::<Result<_>>()?;
        sketching += t.elapsed().as_secs_f64();
        let t = Instant::now();
        // the groups as places in `members`
        let mut at = 0;
        let groups: Vec<Vec<usize>> = batch
            .iter()
            .map(|&k| {
                at += ordered[k].len();
                (at - ordered[k].len()..at).collect()
            })
            .collect();
        for (&k, g) in batch.iter().zip(order_groups(&groups, &sk, &p)?) {
            if by_lineage {
                stand_in_sketch[k] = g.iter().find(|&&x| members[x] == stand_in[k]).map(|&x| sk[x].clone());
            }
            ordered[k] = g.into_iter().map(|x| members[x]).collect();
        }
        ordering += t.elapsed().as_secs_f64();
    }
    // the place of each group among all: by similarity, or where trees are given by them
    let mut place: Vec<usize> = (0..ordered.len()).collect();
    if by_lineage {
        let t = Instant::now();
        let sk: Vec<Sketch> = stand_in_sketch.into_par_iter().zip(&stand_in).map(|(s, &i)| s.map_or_else(|| sketch(i), Ok)).collect::<Result<_>>()?;
        sketching += t.elapsed().as_secs_f64();
        let t = Instant::now();
        let lineages: Vec<&str> = by_group.keys().copied().collect();
        for (at, k) in order_lineages(&lineages, &sk, &p)?.into_iter().enumerate() {
            place[k] = at;
        }
        ordering += t.elapsed().as_secs_f64();
    }
    drop(progress);
    // order of the groups: tree leaf order of their first genome in a tree, then taxonomy
    let mut sp: Vec<(usize, usize)> = ordered
        .iter()
        .enumerate()
        .map(|(k, g)| (g.iter().filter_map(|&i| leaf_rank.get(&genomes[i].accession).copied()).min().unwrap_or(usize::MAX), k))
        .collect();
    sp.sort_by_key(|&(leaf, k)| (leaf, place[k]));
    if !a.tree.is_empty() {
        let placed = sp.iter().filter(|x| x.0 != usize::MAX).count();
        info!("{} tree leaves; {placed}/{} groups placed by tree.", commas(leaf_rank.len() as u64), sp.len());
        if placed == 0 && !leaf_rank.is_empty() {
            let known: std::collections::HashSet<&str> = genomes.iter().map(|g| g.accession.as_str()).collect();
            let hint = gcompress::catalog::source_prefix_hint(leaf_rank.keys().map(|l| l.as_str()), &|a| known.contains(a));
            warn!("None of the {} is an accession of the genome table{hint}: the trees change nothing.", plural(leaf_rank.len() as u64, "tree leaf", "tree leaves"));
        }
    }
    let mut out = std::io::BufWriter::new(std::fs::File::create(&a.output)?);
    for g in sp.iter().map(|&(_, k)| &ordered[k]) {
        for &i in g {
            writeln!(out, "{}", genomes[i].accession)?;
        }
    }
    out.flush()?;
    info!(
        "Wrote {} ({} genomes); sketching {:.0} s, ordering {:.0} s.",
        a.output.display(),
        commas(genomes.len() as u64),
        sketching,
        ordering
    );
    Ok(())
}

fn cmd_repair(a: RepairArgs) -> Result<()> {
    use gcompress::archive::Repair;
    match gcompress::archive::repair_archive(&a.archive)? {
        Repair::Clean => info!("{}: nothing to repair.", a.archive.display()),
        Repair::Truncated(n) => info!("{}: removed {n} bytes left by an interrupted append.", a.archive.display()),
        Repair::FooterMended => info!("{}: mended the damaged first bytes of the last footer; its catalogue was intact.", a.archive.display()),
    }
    Ok(())
}

fn cmd_append(mut a: AppendArgs) -> Result<()> {
    use gcompress::archive::{append_archive, preview_append, AppendOptions};
    use std::collections::{HashMap, HashSet};
    let t0 = Instant::now();
    a.meta = with_view_names(&a.meta, a.ranks.as_deref(), a.representative_column.as_deref());
    if a.prune && a.genomes.is_none() {
        bail!("--prune needs --genomes: it removes the genomes that are not in that table");
    }
    if !a.dry_run {
        // before the input check, which can take long
        std::fs::OpenOptions::new().write(true).open(&a.archive).with_context(|| format!("opening {} for writing", a.archive.display()))?;
    }
    if a.genomes.is_some() {
        info!("Reading genome table from file.");
    }
    let all = a.genomes.as_ref().map(|p| read_genomes_tsv(p)).transpose()?.unwrap_or_default();
    let ar = open_to_change(&a.archive)?;
    if !a.meta.is_empty() {
        // before anything is encoded
        let mut meta = ar.catalog.meta.clone();
        gcompress::archive::merge_meta(&mut meta, &a.meta);
        gcompress::table::ViewNames::from_meta(&meta)?;
    }
    let retaxonomy: HashMap<String, String> =
        all.iter().map(|g| (gcompress::catalog::normalize_accession(&g.accession).to_string(), g.taxonomy.clone())).collect();
    {
        // an empty field is no taxonomy: the stored one is kept (review U16)
        let kept = ar.catalog.genomes.iter().filter(|g| retaxonomy.get(&g.accession).is_some_and(|t| t.is_empty()) && !ar.catalog.taxa[g.taxon as usize].is_empty()).count();
        if kept > 0 {
            warn!("{} of the archive {} no taxonomy in the genome table and {} the one stored.", plural(kept as u64, "genome", "genomes"), if kept == 1 { "has" } else { "have" }, if kept == 1 { "keeps" } else { "keep" });
        }
        let (mut listed, mut changed, mut first) = (0usize, 0usize, None);
        for g in &ar.catalog.genomes {
            let Some(new) = retaxonomy.get(&g.accession).filter(|t| !t.is_empty()) else { continue };
            listed += 1;
            let old = &ar.catalog.taxa[g.taxon as usize];
            if new != old {
                changed += 1;
                // from no taxonomy to one is no surprise
                if !old.is_empty() {
                    first.get_or_insert((&g.accession, old, new));
                }
            }
        }
        if let Some((acc, old, new)) = first.filter(|_| changed * 2 > listed) {
            warn!("The genome table gives {} of the {} genomes it shares with the archive another taxonomy (first: {acc}, from {old:?} to {new:?}). Is it the right table, with the taxonomy written as in the archive? `append --dry-run` lists every change.", commas(changed as u64), commas(listed as u64));
        }
    }
    let mut remove: Vec<String> = Vec::new();
    if a.prune {
        remove.extend(ar.catalog.genomes.iter().filter(|g| !retaxonomy.contains_key(&g.accession)).map(|g| g.accession.clone()));
    }
    if let Some(p) = &a.remove {
        remove.extend(read_accessions(p)?);
    }
    let removed: HashSet<&str> = remove.iter().map(|r| gcompress::catalog::normalize_accession(r)).collect();
    // the genes table is checked before anything is written; its genes once the genomes are in
    let gene_rows = match &a.genes {
        Some((set, file)) => {
            let held: HashSet<&str> = ar.catalog.genomes.iter().map(|g| g.accession.as_str()).collect();
            Some(read_genes_arg(set, file, &a.gene_profile, a.gene_scores, &|x| !removed.contains(x) && (held.contains(x) || retaxonomy.contains_key(x)), Some(&ar.catalog))?)
        }
        None => None,
    };
    let (fresh, skipped) = ar.new_genomes(all);
    let fresh: Vec<_> = fresh.into_iter().filter(|g| !removed.contains(gcompress::catalog::normalize_accession(&g.accession))).collect();
    // a genome that an earlier append removed is still in its pack: if the input has the same
    // content it is listed again and not encoded a second time
    let (restore, fresh) = ar.restorable(fresh)?;
    // a restored genome has its genes again: they are not stored twice, and must not fail the
    // genes of the other genomes once the append is written
    let gene_rows = match (&a.genes, gene_rows) {
        (Some((set, _)), Some(mut rows)) if !restore.is_empty() => {
            if let Some(s) = ar.catalog.gene_sets.iter().find(|s| &s.name == set) {
                let located = s.locate();
                let back: HashSet<&str> = restore.iter().filter(|r| located.contains_key(&(r.entry.pack, r.entry.index))).map(|r| r.entry.accession.as_str()).collect();
                let before = rows.len();
                rows.retain(|r| !back.contains(gcompress::catalog::normalize_accession(&r.accession)));
                if rows.len() < before {
                    info!("Not used: the genes given for {}, since restored genomes have the genes they had in set {set} (`gcompress genes add --replace` replaces them).", plural((before - rows.len()) as u64, "genome", "genomes"));
                }
            }
            Some(rows).filter(|r| !r.is_empty())
        }
        (_, rows) => rows,
    };
    if let (Some((set, _)), Some(rows)) = (&a.genes, &gene_rows) {
        // the first genome that is new, or in the archive (one restored is neither)
        let paths: HashMap<&str, &str> = fresh.iter().map(|g| (gcompress::catalog::normalize_accession(&g.accession), g.path.as_str())).collect();
        let held = ar.catalog.accession_index();
        let known = |r: &&gcompress::genes::GeneRow| {
            let acc = gcompress::catalog::normalize_accession(&r.accession);
            paths.contains_key(acc) || held.contains_key(acc)
        };
        if let Some(first) = rows.iter().find(known) {
            check_first_genes(set, std::slice::from_ref(first), &a.gene_profile, a.gene_scores, &|acc| match paths.get(acc) {
                Some(p) => gcompress::archive::read_genome_file(p),
                None => ar.genome(acc),
            })?;
        }
    }
    let order = a.order.as_ref().map(|p| read_order(p)).transpose()?;
    let representatives: std::collections::HashSet<String> =
        a.representatives.as_ref().map(|p| read_accessions(p)).transpose()?.unwrap_or_default().into_iter().collect();
    if !fresh.is_empty() {
        report_listed(&fresh, a.order.as_deref(), order.as_ref().map(|o| o.keys()), false)?;
    }
    if let Some(p) = &a.representatives {
        // the file is the whole list: one that leaves out most of those marked is likely a
        // list of the new genomes' only
        let held: HashMap<&str, bool> = ar.catalog.genomes.iter().filter(|g| !removed.contains(g.accession.as_str())).map(|g| (g.accession.as_str(), g.representative)).collect();
        let new: HashSet<&str> = fresh.iter().map(|g| gcompress::catalog::normalize_accession(&g.accession)).chain(restore.iter().map(|r| r.entry.accession.as_str())).collect();
        let (old_hits, new_hits) = (representatives.iter().filter(|r| held.contains_key(r.as_str())).count(), representatives.iter().filter(|r| new.contains(r.as_str())).count());
        if old_hits + new_hits == 0 {
            let hint = gcompress::catalog::source_prefix_hint(representatives.iter().map(|r| r.as_str()), &|a| held.contains_key(a) || new.contains(a));
            bail!("none of the {} accessions of {} is in the archive or among the new genomes{hint}", commas(representatives.len() as u64), p.display());
        }
        info!("{}: {} representatives, {} of them in the archive and {} among the new genomes.", p.display(), commas(representatives.len() as u64), commas(old_hits as u64), commas(new_hits as u64));
        let marked = held.values().filter(|&&r| r).count();
        let kept = held.iter().filter(|(a, &r)| r && representatives.contains(**a)).count();
        if kept * 2 < marked {
            warn!("Only {} of the {} genomes now marked as representatives are in {}, which replaces them. Does it list the representatives of the whole archive?", commas(kept as u64), commas(marked as u64), p.display());
        }
    }
    let max_pack_bases = a.max_pack_bases.unwrap_or(PlanOptions::default().max_pack_bases);
    check_pack_options(a.min_pack_bases, max_pack_bases)?;
    let popts = PlanOptions { min_pack_bases: a.min_pack_bases, max_pack_bases, ref_pack_bases: a.max_pack_bases, shared_reference: None, representatives: representatives.clone() };
    let (packs, mut refs) = if a.no_reference || a.anchors > 0 {
        let p = plan_packs(&fresh, order.as_ref(), &popts);
        let n = p.len();
        (p, vec![None; n])
    } else {
        gcompress::archive::plan_append(&ar.catalog, &retaxonomy, &fresh, order.as_ref(), &popts)
    };
    // A new pack and its reference share one 32-bit position space. Where the two do not fit
    // (the reference's FASTA size bounds its symbols), the pack goes without a reference.
    let mut too_big = 0;
    for (p, r) in packs.iter().zip(refs.iter_mut()) {
        let bases: u64 = p.iter().map(|&g| fresh[g].est_bases).sum();
        if r.is_some_and(|r| bases.saturating_add(ar.catalog.packs[r as usize].raw_bytes) > gcompress::gseq::MAX_RESIDUES) {
            *r = None;
            too_big += 1;
        }
    }
    // a table keeps the rows of genomes the archive will hold, in the order its catalogue will
    // have: the genomes it keeps and gets back by their place in its packs, then the new packs
    let tables = {
        let held = ar.catalog.genomes.iter().filter(|g| !removed.contains(g.accession.as_str()));
        let mut kept: Vec<(u32, u32, &str)> = held.chain(restore.iter().map(|r| &r.entry)).map(|g| (g.pack, g.index, g.accession.as_str())).collect();
        kept.sort_unstable();
        let added = packs.iter().flatten().map(|&g| gcompress::catalog::normalize_accession(&fresh[g].accession));
        let rank: HashMap<&str, u64> = kept.iter().map(|k| k.2).chain(added).zip(0..).collect();
        read_table_args(&a.table, &|x| rank.get(x).copied())?
    };
    {
        let cat = &ar.catalog;
        let mut meta = cat.meta.clone();
        gcompress::archive::merge_meta(&mut meta, &a.meta);
        let new: Vec<&str> = tables.iter().map(|t| t.entry.name.as_str()).collect();
        let after: Vec<_> = cat.tables.iter().filter(|t| !new.contains(&t.name.as_str())).cloned().chain(tables.iter().map(|t| t.entry.clone())).collect();
        let sets = with_gene_set(&cat.gene_sets, a.genes.as_ref().filter(|_| gene_rows.is_some()).map(|g| g.0.as_str()));
        say_renamed(Some(cat), &after, &sets, &gcompress::table::ViewNames::from_meta(&meta)?, &new);
    }
    let first_new_pack = ar.catalog.packs.len();
    let base = ar.state;
    // the append opens the archive itself; this copy of the catalogue is no longer needed
    drop(std::mem::ManuallyDrop::into_inner(ar));
    let est: u64 = fresh.iter().map(|g| g.est_bases).sum();
    info!(
        "{} new genomes (~{:.2} Gbp) in {} packs ({} with a reference pack); {} to restore from packs already in the archive; {} already present; {} to remove.",
        fresh.len(),
        est as f64 / 1e9,
        packs.len(),
        refs.iter().filter(|r| r.is_some()).count(),
        restore.len(),
        skipped,
        remove.len()
    );
    if too_big > 0 {
        info!("{too_big} pack(s) are too large to share a position space with their reference pack and are stored without one");
    }
    let codec = CodecOptions { anchors: a.anchors, pieces: a.pieces.unwrap_or(0), ..Default::default() };
    let reps = if a.representatives.is_some() { " representatives=first" } else { "" };
    let params = format!("min_pack_bases={} max_pack_bases={} seq_codec=gseq anchors={}{} {:?}{reps}", a.min_pack_bases, max_pack_bases, a.anchors, pieces_param(&codec), codec.gseq);
    check_pack_sizes(&fresh, &packs, &[])?;
    let table_rows: Vec<(String, u64)> = tables.iter().map(|t| (t.entry.name.clone(), t.entry.rows)).collect();
    let aopts = AppendOptions { remove, retaxonomy, restore, tables, drop_tables: Vec::new(), base: Some(base), representatives: a.representatives.is_some().then_some(representatives) };
    let warn_not_found = |s: &gcompress::archive::AppendSummary| {
        if !s.not_found.is_empty() {
            let shown: Vec<&str> = s.not_found.iter().take(10).map(|a| a.as_str()).collect();
            let more = if s.not_found.len() > shown.len() { ", ..." } else { "" };
            warn!("{} accession(s) to remove are not in the archive: {}{more}", s.not_found.len(), shown.join(", "));
        }
    };
    if a.dry_run {
        // a real append checks the input files while it encodes
        if !fresh.is_empty() {
            info!("Checking that the {} new input files can be read.", commas(fresh.len() as u64));
        }
        check_inputs(&fresh)?;
        let s = preview_append(&a.archive, &fresh, &packs, &refs, &aopts)?;
        warn_not_found(&s);
        let mut out = std::io::BufWriter::new(std::io::stdout().lock());
        writeln!(out, "action\taccession\ttaxonomy\tnew_taxonomy_or_pack\treference_pack")?;
        for (i, (p, r)) in packs.iter().zip(&refs).enumerate() {
            let r = r.map_or_else(|| "-".to_string(), |r| r.to_string());
            for &g in p {
                writeln!(out, "add\t{}\t{}\t{}\t{r}", fresh[g].accession, fresh[g].taxonomy, first_new_pack + i)?;
            }
        }
        for (acc, taxonomy, pack) in &s.restored_genomes {
            writeln!(out, "restore\t{acc}\t{taxonomy}\t{pack}\t-")?;
        }
        for (acc, taxonomy) in &s.removed_genomes {
            writeln!(out, "remove\t{acc}\t{taxonomy}\t-\t-")?;
        }
        for (acc, old, new) in &s.reclassified {
            writeln!(out, "reclassify\t{acc}\t{old}\t{new}\t-")?;
        }
        for (k, v) in &a.meta {
            writeln!(out, "metadata\t{k}\t-\t{}\t-", if v.is_empty() { "(removed)" } else { v })?;
        }
        for (name, rows) in &table_rows {
            writeln!(out, "table\t{name}\t-\t{rows} rows\t-")?;
        }
        if s.marked + s.unmarked > 0 {
            writeln!(out, "representatives\t-\t-\t{} marked, {} no longer\t-", s.marked, s.unmarked)?;
        }
        if let (Some((set, _)), Some(rows)) = (&a.genes, &gene_rows) {
            writeln!(out, "genes\t{set}\t-\t{} genomes\t-", rows.len())?;
        }
        out.flush()?;
        info!(
            "Dry run: would add {} genomes in {} packs ({} with a reference pack), restore {}, remove {} and reclassify {}; {} was not changed",
            s.build.n_genomes,
            s.build.n_packs,
            s.with_reference,
            s.restored,
            s.removed,
            s.retaxonomized,
            a.archive.display()
        );
        return Ok(());
    }
    let s = append_archive(
        &a.archive,
        &fresh,
        &packs,
        &refs,
        &BuildOptions { codec, params, verbose: true, verify: a.verify, meta: a.meta.clone(), max_memory: max_memory(), tables: Vec::new(), genes: None, force: false, keep_going: false, representatives: Default::default(), references: Vec::new() },
        &aopts,
    )?;
    warn_not_found(&s);
    if let (Some((set, file)), Some(rows)) = (&a.genes, gene_rows) {
        add_genes_from(&a.archive, set, file, &rows, a.gene_scores.then_some(true), false, None, gcompress::genes::profile_by_name(&a.gene_profile)?, false)
            .with_context(|| format!("the append to {} is complete, without genes; `gcompress genes add` can add them once they fit", a.archive.display()))?;
    }
    if s.unchanged {
        info!("Nothing to add, restore, remove, reclassify or store: {} is unchanged.", a.archive.display());
        return Ok(());
    }
    if s.marked + s.unmarked > 0 {
        info!("Marked {} of the archive as representatives; {} no longer.", plural(s.marked as u64, "genome", "genomes"), if s.unmarked == 1 { "1 is".to_string() } else { format!("{} are", commas(s.unmarked as u64)) });
    }
    warn_crlf(s.build.crlf_genomes);
    info!(
        "Appended {} genomes in {} packs ({} with a reference pack; {:.3} GB raw), {} restored, {} removed, {} reclassified, {} tables stored; archive {:.3} -> {:.3} GB in {:.1} s",
        s.build.n_genomes,
        s.build.n_packs,
        s.with_reference,
        s.build.raw_bytes as f64 / 1e9,
        s.restored,
        s.removed,
        s.retaxonomized,
        s.tables_written,
        s.old_bytes as f64 / 1e9,
        s.build.archive_bytes as f64 / 1e9,
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}
