# Overview

gCompress can be used from your own programs, without running the command line:

| | [Python module](python.md) | [Rust crate](rust.md) |
|---|---|---|
| Read genomes: all, a taxon, a list, one | yes | yes |
| Read contigs and regions | yes | yes |
| Select with SQL, read tables of metadata | yes | yes |
| Read GFF, gene and protein files | yes | yes |
| Build and change archives | no | yes |
| Stability | may change between 0.x releases | may change between 0.x releases |

Both decode on all cores, and give genomes to your program from memory: nothing is written to disk. The Python module is
built on the Rust crate and decodes with the same code.

In Python:

```python
import gcompress

with gcompress.Archive("collection.gcz") as ar:
    for accession, taxonomy, fasta in ar.genomes(taxon="g__Escherichia"):
        print(accession, len(fasta))
```

In Rust:

```rust
use gcompress::archive::Archive;
use std::sync::Arc;

let ar = Arc::new(Archive::open("collection.gcz".as_ref())?);
for genome in ar.stream(ar.ids_in_taxon("g__Escherichia"), false) {
    let genome = genome?;
    println!("{} {}", genome.accession, genome.fasta.len());
}
```

## Good to know in both

* **Genomes arrive in no particular order.** Packs are decoded side by side, and each genome is handed over as soon as it is
  ready. Its name comes with it.
* **Ask for many genomes in one call.** Reading a genome means decoding its pack up to that genome. A loop that asks for one
  genome at a time decodes the same pack again and again, where one call with a list decodes it once.
* **Memory stays bounded** when genomes are read one after the other, however slowly your program takes them.
* **Genomes are bytes.** They are the FASTA file exactly as it was added, header lines included.

## From other languages

`gcompress extract --tar` writes genomes to a pipe as a tar stream, which most languages can read. See
[](../using/extracting.md#streaming).
