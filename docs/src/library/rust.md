# Rust crate

The crate reads, builds and changes archives. The command-line tool is a layer over it.

## Adding it

The crate is not on crates.io yet, so depend on the repository:

```toml
[dependencies]
gcompress = { git = "https://github.com/cmc-aau/gCompress", default-features = false, features = ["sql"] }
anyhow = "1"
```

It needs Rust 1.91 or later and a C compiler. The features are:

| Feature | Default | Adds |
|---|---|---|
| `sql` | yes | queries and `where` expressions; compiles SQLite in |
| `cli` | yes | the command-line tool, which a library has no use for |

Errors are [`anyhow::Error`](https://docs.rs/anyhow). The interface may change between 0.x releases, so pin a revision with
`rev = "..."`.

## Opening an archive

```rust
use gcompress::archive::Archive;
use std::sync::Arc;

let ar = Arc::new(Archive::open("collection.gcz".as_ref())?);
println!("{} genomes in {} packs", ar.catalog.genomes.len(), ar.catalog.packs.len());
```

The catalogue is read when the archive is opened, and is public: `ar.catalog.genomes` has the name, size, number of contigs and
MD5 of every genome, and `ar.catalog.taxa` the lineages.

```rust
for g in &ar.catalog.genomes {
    let lineage = &ar.catalog.taxa[g.taxon as usize];
    println!("{}\t{lineage}\t{} bases in {} contigs", g.accession, g.seq_len, g.n_records);
}
```

## Choosing genomes

A genome is known by its place in the catalogue, a `u32` id. These give ids:

```rust
let taxon: Vec<u32> = ar.ids_in_taxon("g__Escherichia");
let all: Vec<u32> = (0..ar.catalog.genomes.len() as u32).collect();
let (found, missing) = ar.resolve_accessions(["GCF_000005845.2", "GCF_000006945.2"].into_iter());
```

## Reading genomes

```rust
// one genome: the FASTA file as it was added
let fasta: Vec<u8> = ar.genome("GCF_000005845.2")?;

// many, one after the other. They are decoded in the background, and arrive in no particular order
for genome in ar.stream(taxon.clone(), /* verify: */ false) {
    let genome = genome?;                 // .accession, .taxonomy, .fasta
}

// many, with a function that is called on many threads at once
ar.par_for_each(&all, /* verify: */ false, |entry, fasta| {
    println!("{}\t{}", entry.accession, fasta.len());
    Ok(())
})?;
```

| | Use it when |
|---|---|
| `genome` | you need a single genome. Each call decodes a pack |
| `stream` | your work is sequential, or hands genomes on. At most two genomes per thread wait for you, so memory stays bounded |
| `par_for_each` | your work can run in parallel. It is the fastest. `std::mem::take(fasta)` takes the bytes without a copy |

With `verify`, each genome is compared with its size and MD5. Decoding uses the current [rayon](https://docs.rs/rayon) thread
pool, and as many threads as it has.

## Contigs and regions

```rust
use gcompress::archive::Region;

let regions: Vec<Region> = vec![
    "GCF_000005845.2:NC_000913.3:1001-2000".parse()?,   // from 1, both ends included
    "GCF_000006945.2:NC_003197.2".parse()?,             // a whole contig
];
for r in ar.fetch_regions(&regions) {
    let r = r?;                                         // .seq, .from, .to, .contig_len, .header
    println!("{} bases", r.seq.len());
}

// names and lengths of a genome's contigs, without decoding sequence
let g = &ar.catalog.genomes[taxon[0] as usize];
if let Some(contigs) = ar.read_pack_index(g.pack)?.contigs(g.index as usize)? {
    for c in contigs {
        println!("{}\t{}", String::from_utf8_lossy(c.name()), c.len);
    }
}
```

## Metadata and SQL

```rust
use gcompress::{sql::Sql, table::GenomeView};

let view = Arc::new(GenomeView::new(Arc::clone(&ar))?);
let sql = Sql::open(view, None)?;                       // or Some(ids), to look only at those

let ids: Vec<u32> = sql.ids_where("contigs = 1 AND bases > 5000000")?;
let names: Vec<String> = sql.first_column("SELECT accession FROM genomes ORDER BY bases DESC LIMIT 10")?;
```

`Sql::query` runs any query, and calls a function with each row.

## Genes

```rust
use gcompress::genes::Want;

let want = Want { faa: true, ..Want::NONE };            // or Want::ALL: .gff, .fna and .faa; .rna: transcripts
let proteins = ar.gene_files("GCF_000005845.2", None, want)?.faa;

for item in ar.stream_gene_files(taxon.clone(), None, want, /* verify: */ false)? {
    let (accession, files) = item?;
    println!("{accession}\t{}", files.faa.len());
}
```

The second argument names the gene set. `None` stands for the only one.

## Building an archive

```rust
use gcompress::archive::{build_archive, BuildOptions};
use gcompress::plan::{plan_packs, InputGenome, PlanOptions};

let genomes = vec![InputGenome {
    accession: "sample7".into(),
    path: "sample7.fna.gz".into(),                      // plain, gzip or zstd
    taxonomy: "Bacteria;Bacillota;Bacillus".into(),     // may be empty
    est_bases: 5_000_000,                               // about its size, to plan the packs with
}];
let packs = plan_packs(&genomes, /* order: */ None, &PlanOptions::default());
let options = BuildOptions { verify: true, ..Default::default() };
let summary = build_archive(&genomes, &packs, "mine.gcz".as_ref(), &options)?;
println!("{} -> {} bytes", summary.raw_bytes, summary.archive_bytes);
```

`gcompress::plan::read_genomes_tsv` reads a [genome table](../getting_started/your_genomes.md#the-genome-table) instead. An
archive that exists already is replaced.

`Archive::copy_to` writes a selection of genomes to a new archive without encoding them again. `archive::plan_append` and
`archive::append_archive` add genomes to one, and `archive::add_genes` adds genes. The command line does more checks before it
calls these, so for changing archives it is the better choice unless you need to do it from a program.

## Memory

A pack is decoded or encoded on each thread. Set a budget where that may be too much, in bytes:

```rust
let mut ar = Archive::open("collection.gcz".as_ref())?;
ar.max_memory = gcompress::sysmem::default_budget();    // 80% of what is available, as the command line does
```

`BuildOptions` has a `max_memory` too. Without a budget, a pack is started on every thread, or on every fourth with
`CodecOptions::pieces`.

## Reference

`cargo doc --open`, in `gcompress/`, builds the documentation of every type and function.
