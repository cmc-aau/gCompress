# Rust library

The crate is a library as well as a tool. It is not on crates.io yet, so depend on the repository, without the parts that
only the command line needs:

```toml
[dependencies]
gcompress = { git = "https://github.com/cmc-aau/gCompress", default-features = false, features = ["sql"] }
```

Leave out `sql` as well if you do not need `--where` and queries; SQLite is then not compiled in.

```rust
let ar = std::sync::Arc::new(gcompress::archive::Archive::open(path)?);

// one genome, byte for byte
let fasta: Vec<u8> = ar.genome("GCF_000005845.2")?;

// many genomes: decoded on the thread pool, in no particular order
let ids = ar.ids_in_taxon("g__Escherichia");
for genome in ar.stream(ids.clone(), /*verify=*/false) {
    let genome = genome?;                 // .accession, .taxonomy, .fasta
}

// or with a callback that runs on many threads
ar.par_for_each(&ids, /*verify=*/false, |genome, fasta| { /* ... */ Ok(()) })?;

// parts of contigs
let regions = ["GCF_000005845.2:NC_000913.3:1000001-1001000".parse()?];
for r in ar.fetch_regions(&regions) {
    let seq = r?.seq;
}
```

`cargo doc --open`, in `gcompress/`, builds the full reference. The interface may change between 0.x releases.
