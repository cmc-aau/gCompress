# Threads, memory and logging

These options work with every command:

| Option | Default | Sets |
|---|---|---|
| `-t`, `--threads N` | all cores | the number of threads |
| `--max-memory SIZE` | 80% of the memory available | the memory to plan for, such as `64G`; `0` for no limit |
| `-q`, `--quiet` | | logs only warnings and errors, and shows no progress |

## Memory

One pack is encoded or decoded on each thread, in memory. With [`--pieces`](pieces-option), four threads encode one pack
together, so a build holds a quarter as many.

* **Encoding** takes about 2.3 bytes per base for a pack of one species, and 3.5 for a pack of many. A pack of 2 billion
  bases needs 5 to 7 GB.
* **Decoding** takes a little more than the size of the pack's FASTA text.

gCompress estimates this for each pack, and starts a pack only while the packs in progress fit in the budget. The memory
available is what is free on the machine, or what is left under the limit of a Slurm job or systemd unit, if that is less.
On macOS it is half of the memory installed. A pack that is over the budget by itself still runs, alone.

Packs that refer to the same pack are decoded together, or a few at a time where that would take too much. Verifying and adding
genes take much longer per genome than decoding, so only a few packs are open at once: 4, and one more for every ten threads.

The budget is a plan and not a hard limit, so leave some room when a job is stopped for using too much.

To build with less memory, use `--pieces`, or lower `--max-memory`, or `--threads`, or `--max-pack-bases`.

## Logging

Messages go to standard error, and results to standard output, so output can always be redirected or piped. Commands that
may run for long start with their version and command line, and end with the time taken:

```text
[2026-12-19 13:20:19] INFO: gcompress v0.1.0
[2026-12-19 13:20:19] INFO: gcompress -t 16 build -g genomes.tsv -o gtdb.gcz
[2026-12-19 13:20:19] INFO: Using 16 threads.
...
[2026-12-19 13:22:59] INFO: Execution time: 159.90 seconds
[2026-12-19 13:22:59] INFO: Done.
```

On a terminal, long steps show a progress bar. In a log file they write a line every 30 seconds.

## Exit status

`0` means that all went well. `1` means that something did not: an error, a genome or taxon that was not found, a selection
without genomes, or damage. Whatever could be done was done, and the messages say what was not. A command line that
cannot be understood gives `2`, and a command stopped by a signal 128 plus its number.
