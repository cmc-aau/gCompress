# Command reference

<!-- Written by docs/make_commands.py from `gcompress --help`. Do not edit: run `make commands` in docs/. -->

Every command and option, as `gcompress COMMAND --help` prints them.

## Options of every command

`-t, --threads <THREADS>`
: Worker threads (default: all cores; at most 4096)

`--max-memory <SIZE>`
: Memory to plan for, e.g. 64G or 800M: fewer packs are encoded or decoded at once when their estimated memory would exceed it. 0 sets no limit \[default: 80% of the memory available at start: free memory, or the job's control group limit if lower\]

`-q, --quiet`
: Log only warnings and errors, and show no progress

`-h, --help`
: Print help

`-V, --version`
: Print version

## build 

Build an archive from a genome table 

```text
gcompress build [OPTIONS] --genomes <GENOMES> --output <OUTPUT>
```

`-g, --genomes <GENOMES>`
: TSV: accession, FASTA path (.gz ok), taxonomy\[, genome size bp\]; a header row is skipped if its first column is `accession`. The taxonomy is a lineage, its names separated by `;` (e.g. d\_\_Bacteria;...;s\_\_Escherichia coli), and may be empty; genomes with the same one are packed together

`-o, --output <OUTPUT>`
: Output archive

`--order <ORDER>`
: Optional genome order (one accession per line), applied among genomes with the same taxonomy

`--representatives <REPRESENTATIVES>`
: Accessions of the representative genomes (for GTDB, the species representatives): they go to the front of their pack, so the genomes asked for most often need the least decoding, and are marked in the archive (see --representatives of extract and list) \[alias: --reps\]

`--min-pack-bases <MIN_PACK_BASES>`
: Pool genomes whose taxonomy has fewer than this many bases with those of taxonomic neighbours \[default: 200000000\]

`--max-pack-bases <MAX_PACK_BASES>`
: Split packs larger than this many bases (at most 4,000,000,000) \[default: 2000000000\]

`--shared-reference [<BASES>]`
: Give each group of genomes with the same taxonomy that is larger than one pack a shared reference pack of about this many bases (500000000 if no number is given), which its other packs copy from: for collections with very many genomes of a species. The archive is then smaller, and reading one genome of such a group takes longer

`--seq-codec <SEQ_CODEC>`
: Sequence codec: gseq (reference matching + adaptive range coding) or zstd (fast, larger) \[default: gseq\] \[possible values: gseq, zstd\]

`--anchors <ANCHORS>`
: gseq anchor mode: genomes after the first N of each pack reference only those N anchors and themselves, so a single genome decodes without the rest of its pack (0 = off) \[default: 0\]

`--pieces [<BASES>]`
: Cut genomes into pieces of about this many bases (600000 if no number is given), which several threads compress and read side by side. Packs are then 1-2% larger. With 8 threads, an archive of one pack is built and read about 3 times faster, and one genome is read about 4 times faster. A build takes less memory, but uses 20-55% more processor time: with many packs and enough memory for one on every thread, it may take longer

`--level <LEVEL>`
: zstd level for sequence data (zstd codec) \[default: 15\]

`--window-log <WINDOW_LOG>`
: Maximum zstd window log for sequence data (zstd codec) \[default: 30\]

`--meta <KEY=VALUE>`
: Record a metadata value in the archive, KEY=VALUE (repeatable), e.g. release=R232; `info` shows it

`--ranks <NAME,NAME,...>`
: Name the ranks of the taxonomy, first to last, e.g. kingdom,phylum,class,order,family,genus,species: each is then a column of the genomes (`list --columns`, --where, SQL) and a rank for `taxa -r`, with the name at that place of a genome's lineage. Without it, lineages written d\_\_...;p\_\_...;...;s\_\_... have the columns domain to species

`--representative-column <NAME>`
: The name of the column that says which genomes are representatives (see --representatives), in `list --columns`, --where and SQL \[default: representative\]

`--table <NAME=FILE>`
: Store a table of per-genome metadata, NAME=FILE\[,FILE...\] (repeatable): TSV, or CSV by name; plain, gzip or zstd. Rows are keyed by the column `accession`, else the first column; see `gcompress table add` for more options

`--genes <SET=FILE>`
: Store genes too, SET=FILE: a genes table (see `gcompress genes add`). The table and the genes of its first genome are checked before anything is written, the rest once the genomes are stored; if genes are then refused, the archive is left as it was

`--gene-profile <GENE_PROFILE>`
: With --genes, what the GFF files are: prodigal, ncbi (NCBI's, from PGAP, RefSeq or GenBank) or gff (any GFF3, e.g. Bakta or Prokka); see `gcompress genes add --profile` \[default: prodigal\] \[possible values: prodigal, ncbi, gff\]

`--gene-scores`
: With --genes, keep Prodigal's scores

`--keep-going`
: Leave out a genome whose input file cannot be read (missing, unreadable, truncated gzip, bzip2 or xz) and build the rest; the genomes left out are written to OUTPUT.failed.tsv, a genome table for `append`, and the exit status is 1

`--dry-run`
: Write nothing: check what a build checks before it writes (the output path, the tables, the genes table, pack sizes and every input file) and print the packing plan

`--verify`
: Decode each pack right after encoding it and check every genome against its input

`-f, --force`
: Replace the output archive if it already exists

## extract 

Extract genomes (all, by taxon, or by accession) 

```text
gcompress extract [OPTIONS] <ARCHIVE>
```

`<ARCHIVE>`
: The archive (.gcz)

`--all`
: Select every genome (with --where: every genome for which it is true)

`--taxon <TAXON>`
: Select genomes in a taxon, e.g. "g\_\_Escherichia" or a ';'-separated prefix (repeatable)

`--genome <GENOME>`
: Select genomes by accession (repeatable, or separated by commas)

`--list <LIST>`
: File with one accession per line; `-` reads them from stdin

`--where <EXPR>`
: Keep the genomes for which this SQL expression is true; with --taxon, --genome, --list or --sql, only among those. Any column of `gcompress table schema ARCHIVE genomes`, e.g. "checkm2\_completeness \>= 95 AND checkm2\_contamination \< 5", "ncbi\_country LIKE 'Denmark%'", "genus = 'Escherichia' AND contigs = 1"

`--sql <QUERY>`
: Select the genomes whose accessions an SQL query returns (its first column), e.g. "SELECT accession FROM genomes ORDER BY bases DESC LIMIT 10"

`--representatives`
: Keep the representative genomes: of the whole archive, or among the genomes selected otherwise. For archives told which these are (`--representatives FILE` of build or append) \[alias: --reps\]

`-O, --outdir <OUTDIR>`
: Write one \<accession\>.fna\[.gz\] per genome into this directory

`--nested`
: With -O or --tar, file each genome under directories made from its accession, as on the NCBI FTP site: GCF\_000005845.2 goes to GCF/000/005/845/, so no directory has more than 1,000 entries (the last holds the versions of one assembly)

`--skip-existing`
: With -O, keep the files already there and extract only the genomes whose files are missing: an extract that was stopped is resumed. Files are written under a temporary name and renamed when complete, so one that exists is whole

`--region <REGION>`
: Write a contig, or part of one, to stdout as FASTA: ACCESSION:CONTIG or ACCESSION:CONTIG:FROM-TO, counted from 1 with both ends included. May be repeated

`--regions <FILE>`
: File of regions, one per line (see --region)

`-c, --stdout`
: Write all selected genomes, concatenated, to stdout (see --tar and --tag-headers for ways to keep the genomes apart)

`--tar`
: Write a tar stream to stdout with one \<accession\>.fna\[.gz\] member per genome

`--tag-headers[=<SEP>]`
: Put the genome accession and SEP (default '\|') in front of every sequence name: "\>contig\_1 ..." becomes "\>GCF\_000005845.2\|contig\_1 ..."

`--gzip <GZIP>`
: gzip the output at this level (1-9); with --stdout, one gzip member per genome. Most genomes are written by an encoder for DNA, faster and smaller than any level, and the level then has no effect; gene files and genomes in very many contigs use it

`--verify`
: Check MD5 of every extracted genome

`--keep-going`
: Skip the genomes and genes that cannot be read because the archive is damaged, and extract the rest. Each damaged pack is reported, and the exit status is 1

`--damaged <FILE>`
: With --keep-going, write every genome skipped to this file (TSV: accession, pack, what is lost, problem)

`--null`
: Decode but discard output (throughput test)

`--files <FILES>`
: What to write for each genome, comma-separated: genome (its FASTA, \<accession\>.fna; the default), and from its genes gff, genes and proteins (the GFF, gene FASTA and protein FASTA: \<accession\>\_protein.gff, .fna and .faa for Prodigal's genes; \<accession\>\_genomic.gff, \_cds\_from\_genomic.fna and \_translated\_cds.faa for NCBI's) and transcripts (the RNAs of the GFF, spliced: \<accession\>\_rna\_from\_genomic.fna for NCBI's, .transcripts.fna for other callers'; Prodigal's genes have none) \[default: genome\] \[possible values: genome, gff, genes, proteins, transcripts\]

`--set <SET>`
: The gene set to write genes from, when the archive has several

`--require-genes`
: A selected genome without genes is an error (by default it is skipped, and counted)

`--caller-gc`
: Write each gene's gc\_cont as the gene caller computed it, so that the files are byte for byte the caller's (with a set that keeps scores). By default it is the GC of the gene itself, which Prodigal and Pyrodigal miscount on the minus strand. Prodigal's profile only

## list 

List genomes in an archive 

```text
gcompress list [OPTIONS] <ARCHIVE>
```

`<ARCHIVE>`
: The archive (.gcz)

`--all`
: Select every genome (with --where: every genome for which it is true)

`--taxon <TAXON>`
: Select genomes in a taxon, e.g. "g\_\_Escherichia" or a ';'-separated prefix (repeatable)

`--genome <GENOME>`
: Select genomes by accession (repeatable, or separated by commas)

`--list <LIST>`
: File with one accession per line; `-` reads them from stdin

`--where <EXPR>`
: Keep the genomes for which this SQL expression is true; with --taxon, --genome, --list or --sql, only among those. Any column of `gcompress table schema ARCHIVE genomes`, e.g. "checkm2\_completeness \>= 95 AND checkm2\_contamination \< 5", "ncbi\_country LIKE 'Denmark%'", "genus = 'Escherichia' AND contigs = 1"

`--sql <QUERY>`
: Select the genomes whose accessions an SQL query returns (its first column), e.g. "SELECT accession FROM genomes ORDER BY bases DESC LIMIT 10"

`--representatives`
: Keep the representative genomes: of the whole archive, or among the genomes selected otherwise. For archives told which these are (`--representatives FILE` of build or append) \[alias: --reps\]

`-l, --long`
: Print a table: accession, pack, fasta\_bytes, contigs, bases and taxonomy

`--columns <COLUMNS>`
: Print a table with these columns, comma-separated: accession, pack, index, fasta\_bytes, contigs, bases, md5, verbatim, representative, taxonomy, the ranks (domain, phylum, class, order, family, genus, species, or those the archive names: see `info`), genes (or genes\_SET with several gene sets), and any column of the archive's tables

`--contigs`
: Print one line per contig: accession, contig, length and description (the rest of its header line). Reads the start of each pack; no sequence is decoded

`--no-header`
: Leave out the header row of --long, --columns and --contigs

## taxa 

Count genomes per taxon at a rank 

```text
gcompress taxa [OPTIONS] <ARCHIVE>
```

`<ARCHIVE>`
: The archive (.gcz)

`--all`
: Select every genome (with --where: every genome for which it is true)

`--taxon <TAXON>`
: Select genomes in a taxon, e.g. "g\_\_Escherichia" or a ';'-separated prefix (repeatable)

`--genome <GENOME>`
: Select genomes by accession (repeatable, or separated by commas)

`--list <LIST>`
: File with one accession per line; `-` reads them from stdin

`--where <EXPR>`
: Keep the genomes for which this SQL expression is true; with --taxon, --genome, --list or --sql, only among those. Any column of `gcompress table schema ARCHIVE genomes`, e.g. "checkm2\_completeness \>= 95 AND checkm2\_contamination \< 5", "ncbi\_country LIKE 'Denmark%'", "genus = 'Escherichia' AND contigs = 1"

`--sql <QUERY>`
: Select the genomes whose accessions an SQL query returns (its first column), e.g. "SELECT accession FROM genomes ORDER BY bases DESC LIMIT 10"

`--representatives`
: Keep the representative genomes: of the whole archive, or among the genomes selected otherwise. For archives told which these are (`--representatives FILE` of build or append) \[alias: --reps\]

`-r, --rank <RANK>`
: The rank to list: one the archive names (see `build --ranks`), a prefix its lineages are written with (g for g\_\_Escherichia; domain to species stand for d to s), or a place in the lineage counted from 1 \[default: the last name of each lineage, which is the species where lineages end with one\]

## info 

Summarise an archive: contents, taxa, sizes, packs and unused space 

```text
gcompress info [OPTIONS] <ARCHIVE>
```

`<ARCHIVE>`
: The archive (.gcz)

## stats 

Show archive statistics as key/value lines, with per-stream sizes 

```text
gcompress stats [OPTIONS] <ARCHIVE>
```

`<ARCHIVE>`
: The archive (.gcz)

`--packs`
: Print the pack table instead: id, genomes, FASTA bytes, archive bytes, reference pack

## verify 

Decode every genome and check MD5s against the catalogue 

```text
gcompress verify [OPTIONS] <ARCHIVE>
```

`<ARCHIVE>`
: The archive (.gcz)

`--quick`
: Only check the checksums of the packs and the catalogue: reads the whole archive but decodes nothing, so it finds damaged bytes, not a genome that decodes wrongly

`--damaged <FILE>`
: If the archive is damaged, write every genome that cannot be read, or whose genes cannot, to this file (TSV: accession, pack, what is lost, problem)

## subset 

Write a new archive with a selection of genomes, copying their packs as they are 

```text
gcompress subset [OPTIONS] --output <OUTPUT> <ARCHIVE>
```

`<ARCHIVE>`
: The archive (.gcz)

`--all`
: Select every genome (with --where: every genome for which it is true)

`--taxon <TAXON>`
: Select genomes in a taxon, e.g. "g\_\_Escherichia" or a ';'-separated prefix (repeatable)

`--genome <GENOME>`
: Select genomes by accession (repeatable, or separated by commas)

`--list <LIST>`
: File with one accession per line; `-` reads them from stdin

`--where <EXPR>`
: Keep the genomes for which this SQL expression is true; with --taxon, --genome, --list or --sql, only among those. Any column of `gcompress table schema ARCHIVE genomes`, e.g. "checkm2\_completeness \>= 95 AND checkm2\_contamination \< 5", "ncbi\_country LIKE 'Denmark%'", "genus = 'Escherichia' AND contigs = 1"

`--sql <QUERY>`
: Select the genomes whose accessions an SQL query returns (its first column), e.g. "SELECT accession FROM genomes ORDER BY bases DESC LIMIT 10"

`--representatives`
: Keep the representative genomes: of the whole archive, or among the genomes selected otherwise. For archives told which these are (`--representatives FILE` of build or append) \[alias: --reps\]

`-o, --output <OUTPUT>`
: Output archive

`--force`
: Replace the output archive if it already exists

## compact 

Write a new archive without the space that appends left unused 

```text
gcompress compact [OPTIONS] --output <OUTPUT> <ARCHIVE>
```

`<ARCHIVE>`
: The archive (.gcz)

`-o, --output <OUTPUT>`
: Output archive

`--force`
: Replace the output archive if it already exists

## completions 

Print a completion script for a shell 

```text
gcompress completions [OPTIONS] <SHELL>
```

`<SHELL>`
: \[possible values: bash, elvish, fish, powershell, zsh\]

## append 

Add genomes to an archive in place, e.g. to bring it to a new release of a collection 

```text
gcompress append [OPTIONS] <ARCHIVE>
```

`<ARCHIVE>`
: The archive (.gcz)

`-g, --genomes <GENOMES>`
: TSV: accession, FASTA path, taxonomy\[, genome size bp\]. Genomes not yet in the archive are added; genomes already in it take this taxonomy (an empty one keeps the taxonomy stored). May be left out when only --remove, --meta, --ranks, --representative-column, --table, --genes or --representatives is given

`--table <NAME=FILE>`
: Store a table of per-genome metadata, NAME=FILE\[,FILE...\] (repeatable); it replaces the table of that name. Rows are keyed by the column `accession`, else the first column

`--meta <KEY=VALUE>`
: Set a metadata value, KEY=VALUE (repeatable); `KEY=` removes the key

`--ranks <NAME,NAME,...>`
: Name, or name anew, the ranks of the taxonomy, first to last, e.g. kingdom,phylum,class,order,family,genus,species: each is then a column of the genomes (`list --columns`, --where, SQL) and a rank for `taxa -r`, with the name at that place of a genome's lineage. Without it, lineages written d\_\_...;p\_\_...;...;s\_\_... have the columns domain to species

`--representative-column <NAME>`
: Name the column that says which genomes are representatives (see --representatives); `representative` unless the archive was given another name

`--prune`
: Also drop archive genomes that are not in --genomes (catalogue only; space is kept)

`--remove <REMOVE>`
: File with accessions to drop

`--order <ORDER>`
: Optional genome order for the new genomes (see `order`)

`--representatives <REPRESENTATIVES>`
: Accessions of all representative genomes (for GTDB, the species representatives), new genomes and old: they replace those the archive has marked (see --representatives of extract and list), and among the new genomes they go to the front of their pack \[alias: --reps\]

`--min-pack-bases <MIN_PACK_BASES>`
: \[default: 200000000\]

`--max-pack-bases <MAX_PACK_BASES>`
: Split packs larger than this many bases (at most 4,000,000,000) \[default: 2000000000; a pack that refers to one in the archive is split at the size of that one, but not below 250000000, so that the append does not wait for one large pack\]

`--anchors <ANCHORS>`
: \[default: 0\]

`--pieces [<BASES>]`
: Cut new genomes into pieces of about this many bases (600000 if no number is given): see `gcompress build --pieces`

`--no-reference`
: Do not let new packs reference existing packs (larger, but every pack stays independent)

`--genes <SET=FILE>`
: Store genes too, SET=FILE: a genes table (see `gcompress genes add`). The table and the genes of its first genome are checked before anything is written, the rest once the genomes are stored; if genes are then refused, nothing is written to OUTPUT and the genomes are kept as OUTPUT.without-genes.gcz

`--gene-profile <GENE_PROFILE>`
: With --genes, what the GFF files are: prodigal, ncbi (NCBI's, from PGAP, RefSeq or GenBank) or gff (any GFF3, e.g. Bakta or Prokka); see `gcompress genes add --profile` \[default: prodigal\] \[possible values: prodigal, ncbi, gff\]

`--gene-scores`
: With --genes, keep Prodigal's scores

`--verify`
: Decode each new pack right after encoding it and check every genome against its input

`--dry-run`
: Change nothing: list on stdout what would be added (with its new pack and reference pack), restored, removed and reclassified

## repair 

Remove the unfinished tail an interrupted `append` left behind 

```text
gcompress repair [OPTIONS] <ARCHIVE>
```

`<ARCHIVE>`
: The archive (.gcz)

## order 

Order genomes by similarity within their species, and species within their lineage (for `build --order`) 

```text
gcompress order [OPTIONS] --genomes <GENOMES> --output <OUTPUT>
```

`-g, --genomes <GENOMES>`
: TSV: accession, FASTA path (.gz ok), taxonomy\[, genome size bp\]; a header row is skipped if its first column is `accession`. The taxonomy is a lineage, its names separated by `;` (e.g. d\_\_Bacteria;...;s\_\_Escherichia coli), and may be empty; genomes with the same one are packed together

`-o, --output <OUTPUT>`
: Output: one accession per line

`--min-group <MIN_GROUP>`
: Genomes are ordered among those with the same taxonomy (a species, where lineages end with one; all of them, where none has a taxonomy). Groups with fewer genomes than this keep accession order; only one genome of them is read, and with --tree none \[default: 3\]

`--min-group-bases <MIN_GROUP_BASES>`
: Only order groups with at least this many bases (e.g. the build's --max-pack-bases: groups that fit in one pack gain little from ordering) \[default: 0\]

`--tree <TREE>`
: Newick trees whose leaves are accessions (e.g. GTDB's bac120 and ar53 with the RS\_ and GB\_ taken off their leaves; .gz ok): lineages are written in leaf order of their genomes, and those with no genome in a tree follow in taxonomy order. Without a tree, species are ordered by similarity within their genus, genera within their family, and so on for whatever levels the lineages have, by one genome of each species

`-k, --k <K>`
: k-mer length (1-31) \[default: 21\]

`--scaled <SCALED>`
: Keep one in this many different k-mers of each genome in its FracMinHash sketch (at least 1). Where all genomes of a group are too small to keep about 1,000, more are kept \[default: 1000\]

`--leaf-max <LEAF_MAX>`
: The most genomes in one tree of similarity (at least 2). A tree of 50,000 takes 10 GB of memory besides the sketches, and one of half as many a quarter of that. A larger group gets a tree of this many of its genomes, the most different ones, and the others are ordered around the nearest of these \[default: 50000\]

## table 

Add, drop, export or describe tables of per-genome metadata 

### table add 

Add a table: one row per genome, keyed by accession (TSV, or CSV by name; plain, gzip or zstd). Several files are stacked by column name 

```text
gcompress table add [OPTIONS] <ARCHIVE> <NAME> <FILES>...
```

`<ARCHIVE>`
: The archive (.gcz)

`<NAME>`
: Table name: lowercase letters, digits and '\_', e.g. metadata

`<FILES>...`
: Files to read

`--key <KEY>`
: Column holding the accessions \[default: `accession`, else the first column\]

`--types <COLUMN=TYPE>`
: Set column types instead of inferring them: COLUMN=TYPE, comma-separated, with TYPE one of integer, real, boolean, date, text

`--null <VALUE>`
: Also read this value as missing, in every column (repeatable), e.g. --null unknown. Empty cells, NA, N/A, na, n/a, and none and null in any case always are. With --merge it applies to FILES only: the values already stored stay as they are

`--replace`
: Replace the table of this name

`--merge`
: Merge into the table of this name: the values in FILES replace its values for the same accession and column; its other rows are kept, and so is a genome's value in a column that the file with its row lacks. A column keeps its type: a value that does not fit is refused unless --types makes the column text

### table drop 

Drop a table 

```text
gcompress table drop [OPTIONS] <ARCHIVE> <NAME>
```

`<ARCHIVE>`
: The archive (.gcz)

`<NAME>`
: &nbsp;

### table export 

Write a table as TSV 

```text
gcompress table export [OPTIONS] <ARCHIVE> <NAME>
```

`<ARCHIVE>`
: The archive (.gcz)

`<NAME>`
: &nbsp;

`-o, --output <OUTPUT>`
: Write to this file instead of stdout

`--columns <COLUMNS>`
: Only these columns, comma-separated

`--no-header`
: Leave out the header row

### table schema 

List the tables, or the columns of one with their types (also `table list` and `table describe`) 

```text
gcompress table schema [OPTIONS] <ARCHIVE> [NAME]
```

`<ARCHIVE>`
: The archive (.gcz)

`[NAME]`
: A table, or `genomes` for every column SQL and `list --columns` can use \[default: list the tables\]

`--summary`
: Also show each column's range or most common values (decodes the table)

## sql 

Run an SQL query over the genomes and tables of an archive; prints TSV 

```text
gcompress sql [OPTIONS] <ARCHIVE> <QUERY>
```

`<ARCHIVE>`
: The archive (.gcz)

`<QUERY>`
: One query. `genomes` has a row per genome with the catalogue's columns and every table's; each table is also there by its own name. E.g. "SELECT genus, count(\*) FROM genomes GROUP BY genus"

`--csv`
: Write CSV instead of TSV

`--no-header`
: Leave out the header row

`--timeout <SECONDS>`
: Stop the query if it runs longer than this many seconds \[default: no limit\]

## genes 

Add or drop genes: gene calls kept as coordinates on the stored genomes (see `extract --files gff,genes,proteins`) 

### genes add 

Add genes from GFF files: Prodigal's (and Pyrodigal's and Prodigal-gv's), NCBI's with --profile ncbi, or any other caller's with --profile gff. Each GFF must have been called on the genome as stored, and state its translation table (or the genes table gives it); if any genome's genes are refused, every genome is still checked and nothing is written, unless --skip-refused 

```text
gcompress genes add [OPTIONS] <ARCHIVE> <SET> <GENES>
```

`<ARCHIVE>`
: The archive (.gcz)

`<SET>`
: Gene set: lowercase letters, digits and '\_', e.g. prodigal. A new set is created

`<GENES>`
: Genes table, tab-separated: accession, GFF path, and optionally the translation table and the gene, protein and transcript FASTA paths (checked against what gCompress writes, apart from gene GC). The table is for CDS whose GFF line states none; with the ncbi and gff profiles, a CDS that states one keeps it. Plain, gzip or zstd files

`--gene-scores`
: Keep Prodigal's scores (decided when the set is created)

`--profile <PROFILE>`
: What the GFF files are: prodigal (Prodigal's GFF, with its gene and protein FASTA; Pyrodigal's and Prodigal-gv's too), ncbi (NCBI's GFF from PGAP, RefSeq or GenBank, with its cds\_from\_genomic and translated\_cds FASTA) or gff (any GFF3, e.g. Bakta, Prokka, FragGeneScan, Balrog; the gene and protein FASTA take the form of the caller's files when they are given, else of the caller the GFF shows). Decided when the set is created \[default: prodigal\] \[possible values: prodigal, ncbi, gff\]

`--replace`
: Replace the genes of genomes that already have genes in the set

`--refused <FILE>`
: If genes are refused, write every refused genome and why to this file (TSV)

`--skip-refused`
: Store the genes of the genomes that fit, and skip those refused (by default nothing is written if any is refused). With --replace, a refused genome keeps its old genes

### genes drop 

Drop a gene set, or the genes of some genomes; the space is unused until `compact` 

```text
gcompress genes drop [OPTIONS] <ARCHIVE> <SET>
```

`<ARCHIVE>`
: The archive (.gcz)

`<SET>`
: &nbsp;

`--list <LIST>`
: Drop only the genes of the genomes in this file (one accession per line)

