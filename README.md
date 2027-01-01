# kira-bam

High-performance BAM/SAM/CRAM toolkit written in Rust 2024. CLI with samtools-compatible workflows — 31 subcommands, from `view`/`sort`/`index`/`merge`/
`markdup`/`flagstat` through `stats`, `mpileup`, `consensus` and the amplicon
tools ([full list below](#commands)) — plus a library API for embedding directly
into aligners and variant callers, designed to fuse the classic
`bwa | samtools sort | samtools markdup | samtools index` cascade into one
streaming pass.

## Goals

- 99% byte-compatible outputs against `samtools` on the same inputs.
- Wall-clock ≤ `samtools` on every command at the same `-@` thread count.
- Library-first design: `kira-ls-aligner` embeds `kira-bam` for fused
  align→sort→markdup→index, no intermediate SAM/BAM files.

## Installation

Download the standalone `kira-bam` executable from the **Assets** section of
[new GitHub releases](https://github.com/ARyaskov/kira-bam/releases).
Choose Linux or macOS on x86_64 or ARM64, or Windows on x86_64.
Verify the downloaded file against `SHA256SUMS` before renaming it.
On Linux and macOS, rename it to `kira-bam` and run `chmod +x kira-bam`.
On Windows, use `kira-bam.exe`.

From source (Rust 1.95+):

```bash
cargo install --path .
```

Binary name: `kira-bam`.

## Commands

The 31 subcommands follow samtools conventions with command-specific differences described below. `kira-bam <command> --help` prints the full flag list.

### Conventions

| Flag | Meaning |
| --- | --- |
| `-@, --threads N` | BGZF workers. Default 0, except for `view` (4) and `sort` (8). |
| `-T, --reference REF.fa` | Reference FASTA — required to read or write CRAM. The `.fai` must sit next to it. |
| `-o, --output PATH` | Output path. Text-producing commands default to stdout. |
| `-u, --uncompressed` | Write BGZF level 0. |
| `--no-PG` | Do not append the `@PG` provenance record to the output header. |

For `depth`, `coverage`, `fastq`, `flagstat`, `stats`, `index` and `split`, `-@`
parallelizes sequential BGZF file input. For `fixmate`, `markdup`, `merge`,
`collate`, `addreplacerg`, `ampliconclip` and `import`, it parallelizes
compressed BAM output. These commands and `calmd` use synchronous I/O for
0 or 1 and cap the BGZF pool at 8 workers. `calmd` and `view` prioritize
compressed BAM output and otherwise parallelize sequential BGZF file input.
Indexed region reads, stdin, CRAM and uncompressed output use synchronous I/O.
`view` and `sort` count the producer within N and reserve up to 8 BGZF workers.
`sort` also uses a local pool to order records.

Input format (SAM / BAM / CRAM) is sniffed from the magic bytes, not from the
file extension — a mismatched extension only prints a warning. Four commands
spell the reference differently, following samtools: `collate` uses `-T` for its
temp directory so its reference is long-only (`--reference`), `mpileup` takes
`-f/--fasta-ref`, `stats` takes `-r/--reference`, and `calmd` takes it as a
positional argument.

### Record integrity

Encoding failures abort the command by default. Regular output files are
published only after a successful finish. When writing to a pipe, check the
exit status before using any bytes already received.

For recovery, `view`, `sort`, `collate`, `fixmate`, `calmd`, `reheader`,
`addreplacerg`, `ampliconclip` and `split` accept `--skip-invalid`. This option
skips individually rejected SAM or BAM records and prints a JSON summary
to stderr after a successful write, for example
`{"command":"sort","read":3,"written":2,"rejected":1,"filtered":0}`.
Filters are counted separately. Input decoding, temporary file failures,
CRAM container errors and output stream failures remain fatal. Recovery
may break pairs, so inspect the counts before further analysis.

Reference-aware operations compare sequence names, lengths and available
`@SQ M5` checksums. Conflicting checksums, missing FASTA contigs and
inconsistent lengths fail before output. A missing M5 produces a warning
because matching names and lengths alone cannot establish identity. When
combining inputs, `merge` and `cat` omit a checksum if a contributing
header lacks it. `mpileup` maps each input by sequence name and requires
compatible reference order. It reads stdin directly, including with BAQ.

### Read, filter, write

```bash
kira-bam view     [-b|-S|-C|-u] [-h|-H] [-f INT] [-F INT] [-q INT] [-c] [--drop-tags]
                  [-v REGION]... [-T ref.fa] [-@ N] [-o OUT] [--no-PG] in.bam [region ...]
kira-bam head     [-n INT] [-h INT] [-T ref.fa] [-o OUT] in.bam
kira-bam cat      -o out.bam [-l INT] [-h HEADER] [-T ref.fa] [--no-PG] in1.bam in2.bam ...
kira-bam split    [-f FORMAT] [-d TAG] [-@ N] [-T ref.fa] [--no-PG] in.bam
kira-bam reheader -o out.bam [-T ref.fa] [--no-PG] new_header.sam in.bam
kira-bam addreplacerg -o out.bam -r "ID:foo\tSM:bar" [-m MODE] [-u] [-@ N] [-T ref.fa] [--no-PG] in.bam
kira-bam quickcheck [-v] [-q] [-u] in1.bam in2.bam ...
```

- **`view`** — `-b`/`-S`/`-C`/`-u` select the output format (`-C` needs `-T`),
  `-h`/`-H` control the header, `-f`/`-F` take decimal or `0x`-hex flag masks,
  `-q` filters on MAPQ, `-c` counts instead of printing, `--drop-tags` drops every aux
  tag, and `-v/--exclude-region` (repeatable) subtracts regions from the output.
  Positional regions need a `.bai`/`.csi` index alongside the input. Use
  `view -X input.bam index.bai region` to specify a different index path.
- **`head`** — first `-n` records (default 5); `-h` limits the header lines
  printed (0 = all).
- **`cat`** — concatenates BAMs that share a header, without recompressing the
  bodies. `-l -1` keeps the default level, `0` writes uncompressed; `-h` takes
  the header from another file instead of input #0.
- **`split`** — one output file per distinct tag value. `-d` picks the tag
  (default `RG`), `-f` the filename pattern, where `%*` expands to the input
  file stem and `%!` to the tag value (default `%*_%!.bam`).
- **`reheader`** — replaces the header; every record is decoded and re-encoded
  into a fresh BAM file, not copied as raw blocks (`cat` is the raw-block copy).
  `-o` is mandatory: unlike samtools, kira-bam never rewrites in place.
- **`addreplacerg`** — `-r` is the new `@RG` line; `-m` is one of `orphan-only`
  (default), `overwrite_all`, `overwrite_orphans`, `lenient`.
- **`quickcheck`** checks the file type, alignment header and applicable
  BGZF or CRAM EOF marker without decoding interior records. A successful
  check cannot rule out corruption in the middle of a file. `-u` allows
  sequence data without reference targets. Unknown formats still fail.
  `-v` lists failed paths on stdout and `-q` suppresses warnings.
  Exit status combines the bits for open failure (2), unknown format (4),
  invalid header or missing targets (8) and missing EOF marker (16).

### Order, merge, deduplicate

```bash
kira-bam sort    [-n] [-u|-l INT] [-m MEM] [--tmpdir DIR] [--reference ref.fa]
                 [-f INT] [-F INT] [--markdup] [-@ N] [-o out.bam] [--no-PG] in.bam
kira-bam collate [-f] [-r BUCKETS] [-T TMPDIR] [--reference ref.fa] [-@ N] [--no-PG] in.bam out_prefix
kira-bam merge   -o out.bam [-n] [-f] [-u] [-T ref.fa] [-@ N] [--no-PG] in1.bam in2.bam ...
kira-bam fixmate [-r] [-m] [-c] [-u] [-@ N] [-T ref.fa] [--no-PG]
                 [--assume-query-grouped] [--samtools-compat] in.namesorted.bam out.bam
kira-bam markdup [-r] [-d INT] [-s STATS] [-S] [-u] [-@ N] [-T ref.fa]
                 [--memory SIZE] [--tmpdir DIR] [--barcode-tag TAG] [--mode-ancient]
                 [--include-fails] [--allow-approximate]
                 [--no-PG] in.sorted.bam out.bam
```

- **`sort`** — coordinate order by default, `-n` for natural qname order. `-m`
  is the approximate total in-memory chunk budget — not per-thread as in
  samtools (`-@` controls compression workers and adds their separate buffer
  memory) — and accepts `768M`, `4G`, a plain byte count (1 MiB floor), or
  `auto` (3/4 of total RAM, floor 512 MB). `-f`/`-F` drop records
  by flag mask during the pass. `--markdup` folds duplicate marking into the
  sort — same result as piping into `markdup`, one BAM roundtrip cheaper — and
  is tuned by `--markdup-barcode-tag`, `--markdup-mode-ancient` and
  `--markdup-supplementary`; it only applies when the input fits in a single
  in-memory chunk. If the sort would spill, it fails with an error and writes
  no output — raise `-m` (or use `-m auto`), or run `kira-bam markdup`
  separately on the sorted output.
- **`collate`** — groups records of the same qname together without a full
  name-sort. Writes `<out_prefix>.bam`. `-f` collates only primary alignments;
  `-r` sets the hash bucket count (default 1048576 — larger means less spill and
  more RAM); `-T` is the temp directory.
- **`merge`** — merges already-sorted inputs; `-n` for name-sorted inputs, `-f`
  overwrites an existing output.
- **`fixmate`** — updates mate coordinates and signed TLEN using the two
  mapped 5′ boundaries. It clears an implausible proper-pair bit and preserves
  the aligner's decision for plausible pairs. It updates `MC` and `MQ` from
  the mate and synchronizes supplementary alignments with the opposite
  primary. `-m` adds the mate score `ms` used by duplicate marking.
  `-c` adds the template CIGAR `ct` to the leftmost mapped mate on a shared
  reference. `-r` removes unmapped and secondary records while retaining
  mapped orphans. Input must be grouped by query name.
  `--assume-query-grouped` skips the header check when mates are adjacent.
  By default stale mate-unmapped flags are corrected and absent qualities
  contribute zero to `ms`. `--samtools-compat` reproduces samtools 1.25
  behavior for stale mate fields, missing qualities and extra primaries.
- **`markdup`** — flags FLAG 0x400; `-r` removes the duplicates instead. `-d`
  enables optical-duplicate detection at a pixel distance (cluster coordinates
  are parsed from Illumina read names) and reports the optical subset in the
  `-s` stats file. `--barcode-tag` groups by UMI / molecular index (e.g. `RX`),
  `--mode-ancient` collapses forward and reverse strands together for aDNA, and
  `-S` also flags the supplementary/secondary records of a duplicate template.

For mapped pairs, both `markdup` and `sort --markdup` require a valid
mate position, mate reference, `MC` and nonnegative integer `ms`. Run
`collate`, `fixmate -m` and coordinate sort first. Keep mate metadata and
barcodes synchronized. The streaming algorithm checks the fields on each
record without cross-checking them against a second copy of the template.
Use `markdup --allow-approximate` only if clipped starts and a read-name
tie-break are acceptable. This mode ignores the mate tags for all pairs.
QC-failed reads are excluded by default. With `markdup --include-fails`,
passing pairs take priority over failed pairs and single reads compete
by quality score.

Standalone `markdup` uses a sliding coordinate window and a temporary file
of decisions indexed by record order. Keep the input file unchanged until
the command finishes. Long fragments, distant clipping, cross-contig pairs,
order violations, `-S`, optical analysis and window overflow can trigger
external sorting. This may require another input scan and scratch space
proportional to the input. `--tmpdir` chooses the scratch directory.
`--memory` sets an approximate decision budget (default `64M`, minimum
`4K`). Codec buffers, file buffers and individual oversized records use
additional memory. Dense optical groups can require quadratic work on disk.
The embedded in-memory API and fused sort keep their own memory policies.

### Index

```bash
kira-bam index [-b|-c] [--min-shift N] [--depth auto|N] [-@ N] [-o OUT] in.sorted.bam
kira-bam faidx [--line-width N] [-o OUT] ref.fa [region ...]
kira-bam fqidx [-o OUT] reads.fastq [name ...]
kira-bam dict  [-a ASSEMBLY] [-s SPECIES] [-u URI] [-o OUT] ref.fa
```

- **`index`** — BAI by default, `-c` forces CSI (needed for chromosomes larger
  than 2^29 bp). With `--min-shift` defaulting to 14, `--depth auto` chooses
  the smallest depth satisfying `2^(min_shift + 3*depth) >= max(LN)`.
  An explicit depth from 0 to 9 must cover the entire dictionary.
- **`faidx`** — builds `ref.fa.fai` if missing, then extracts the requested
  regions (`chr` or `chr:start-end`) as FASTA at `--line-width` columns
  (default 60). With no region it just (re)builds the index.
- **`fqidx`** — the same for FASTQ: indexes the file, and prints each named read
  as a 4-line FASTQ record.
- **`dict`** — writes a `@HD`/`@SQ` sequence dictionary (with M5 checksums) for
  a FASTA, to stdout unless `-o` is given. `-a`/`-s`/`-u` fill in the `AS`, `SP`
  and `UR` fields.

### Statistics and coverage

```bash
kira-bam flagstat      [-O text|json] [-T ref.fa] [-@ N] in.bam
kira-bam idxstats      in.indexed.bam
kira-bam stats         [-r ref.fa] [-t regions.bed] [--sample-name NAME] [-q INT] [-@ N] [-o OUT] in.bam
kira-bam depth         [-a|-aa] [--samtools-compat] [-b regions.bed] [-r REGION]... [-q INT] [-Q INT]
                       [-T ref.fa] [-@ N] [-o OUT] in.indexed.bam
kira-bam coverage      [--quality-policy samtools|measured] [-r REGION]... [-q INT] [-Q INT] [-H] [--columns LIST]
                       [-T ref.fa] [-@ N] [-o OUT] in.bam
kira-bam bedcov        [-Q INT] [-o OUT] regions.bed in1.bam [in2.bam ...]
kira-bam samples       [-X] [-T ref.fa] [-o OUT] in1.bam [in2.bam ...]
kira-bam ampliconstats [--primers|--intervals] [--metrics] [-m INT] [-d INT] [-q INT]
                       [-T ref.fa] [-o OUT] amplicons.bed in1.bam [in2.bam ...]
```

- **`flagstat`** — the usual QC-pass/QC-fail counts; `-O json` emits the machine
  form.
- **`idxstats`** — per-reference mapped/unmapped counts read straight from the
  `.bai`/`.csi`, so it needs an indexed BAM and no body scan.
- **`stats`** — the `samtools stats` report. `-r` is a reference FASTA used to
  decode CRAM input only: the GC histogram is emitted unconditionally and no
  error-rate sections are currently produced. `-t` restricts to a BED, `-q`
  sets a MAPQ floor, `--sample-name` annotates the output.
- **`depth`** — per-base depth. `-a` also prints zero-coverage positions, `-b`
  restricts to a BED and `-r` (repeatable) to regions. Like samtools, `-q` sets
  the base quality floor and `-Q` sets the MAPQ floor. The long options
  `--min-baseq` and `--min-mapq` retain their meaning. Use `-g` to remove
  flags from the default exclusion mask and `--require-flags` to require all
  bits of a mask. Sparse output jumps over uncovered gaps by default.
  `--samtools-compat` emits zero rows within alignment spans, including
  reference skips, even without `-a`. Use `-aa` to include unused contigs.
- **`coverage`** — one summary row per reference (or per `-r` region). `-H`
  suppresses the header line; `--columns` takes a comma-separated subset of
  `rname,startpos,endpos,numreads,covbases,coverage,meandepth,meanbaseq,meanmapq`.
  The optional `missingbaseq` and `missingmapq` columns count unavailable
  base qualities and read mapping qualities after filtering. By default
  `coverage`, `depth` and native `mpileup` use 255 for these sentinel values
  in numeric filters. The default coverage means also include 255.
  `--quality-policy measured` adds both counts, excludes missing qualities
  from means and reports `NA` for an empty denominator. Filtering is unchanged.
  If SEQ itself is absent, coverage counts the span but omits the missing
  observations from mean base quality. Depth and pileup use Q0 for that case.
- **`bedcov`** — preserves each BED data row, including extra and empty
  fields, then appends one coverage column per input BAM in argument order.
- **`samples`** — lists the `SM:` values found in `@RG` headers, one row per
  sample; `-X` prints one row per `@RG` instead.
- **`ampliconstats`** reads BED6 panels in primer order. Consecutive `+`
  primers followed by `-` primers on a contig define one amplicon, including
  alternative primers. Its interior runs from the largest left BED end to
  the smallest right BED start (zero-based, half-open). Primer mode matches
  clipped paired forward starts or reverse and unpaired ends within `-m`
  bases (default 30). Later panel entries win ambiguous assignments.
  The compact TSV reports one-based inclusive coordinates, assigned reads
  overlapping the interior, mean aligned depth and percentage of positions
  with depth at least `-d` (default 1). Only M, = and X contribute bases.
  These boundaries and gap rules can differ from samtools 1.25 FDEPTH and
  FPCOV. The output is not a plot-ampliconstats report.
  Unstranded BED targets use the existing indexed BAM count table.
  `--metrics` adds depth and breadth to that table. Use `--intervals` to
  force independent targets or `--primers` to require a stranded panel.

### Pileup and consensus

```bash
kira-bam mpileup   [-f ref.fa] [-B | -E] [-A] [-x] [-r REGION]... [-q INT] [-Q INT] [-d INT] [-a] [-o OUT] in.bam ...
kira-bam consensus [--mode majority|iupac|quality-weighted|reference-projected] [--indels]
                   [-q INT] [-Q INT] [-d INT] [--call-fraction F] [--line-width N]
                   [-T ref.fa] [-o OUT] in.sorted.bam
kira-bam tview     -p chr:pos [-w INT] [-d INT] [--no-color] in.indexed.bam [ref.fa]
```

- **`mpileup`** computes extended base alignment quality (BAQ) in Rust by
  default with `-f`. No external executable is required. Use `-B` to disable
  BAQ or `-E` with `-f` to ignore precomputed `BQ` offsets and recalculate.
  The default uses valid `BQ:Z` offsets and leaves already adjusted `ZQ:Z`
  qualities alone. Reads with missing qualities or a reference skip do not
  undergo realignment. The banded forward-backward algorithm adjusts base
  qualities before mate-overlap handling and the `-Q` filter. Without `-f`,
  BAQ is off. `-A` includes anomalous pairs and `-x` disables mate-overlap
  adjustment. The default filters exclude UNMAP, SECONDARY,
  QCFAIL and DUP. Each input contributes its own depth, bases and qualities.
  `-d` controls per-input read admission (default 8000, 0 unlimited) before
  `-Q` (default 13). A first read at a later start can raise depth above
  this value. A fully filtered column gets the `0 * *` triplet.
  Repeat `-r` to query a union of regions. Native BAM queries merge BAI/CSI
  chunks and retain reads spanning the boundary. `-a` fills gaps on represented
  references. With BAQ and indexed BAM inputs, `-a` omits requested spans
  with no overlapping reads. For streamed BAQ input, `-a` can emit zero-depth
  rows for such a span when the contig has reads elsewhere.
- **`consensus`** emits wrapped FASTA in dictionary order. Use `-T` to
  resolve explicit `=` bases in SEQ. A call requires `-d` observations
  (default 1) and `--call-fraction` support (default 0.5). Reference skips
  never vote. Gaps and unresolved calls become N. `majority` counts bases
  equally and returns N for ties. `iupac` combines canonical alleles with
  at least 20% support each if their combined support passes the threshold.
  `quality-weighted` weights votes by `1 - 10^(-Q/10)`. Missing quality and
  Q0 provide no weight. This is a weighted vote, distinct from the Bayesian
  caller in samtools. `reference-projected` counts deletion votes but writes
  N at a deleted position, keeping reference coordinates intact.
  In the other modes, `--indels` lets supported deletions shorten the sequence
  and votes on whole insertion alleles once per interbase boundary.
  Insertions must also pass `-Q` at their lowest-quality base. Without this
  option the output retains the reference length and insertions are ignored.
- **`tview`** — non-interactive text alignment viewer: prints a fixed-width pile
  around `-p chr:pos` (samtools `tview -d T` style), `-w` bases wide and at most
  `-d` reads deep. `--no-color` suppresses the ANSI escapes.

### Conversion and clipping

```bash
kira-bam fastq        [-1 R1] [-2 R2] [-s SINGLETONS] [-0 ORPHANS] [--fasta] [-N]
                      [--collate] [-T ref.fa] [-@ N] in.bam
kira-bam import       -o out.bam [-s SAMPLE] [-g RG_ID] [-C] [-u] [-@ N] [--no-PG] r1.fq [r2.fq]
kira-bam calmd        [-b] [-u] [-e] [--samtools-compat] [-@ N] [-o OUT] [--no-PG] in.bam ref.fa
kira-bam ampliconclip -b primers.bed -o out.bam [--hard-clip] [--strand] [--both-ends]
                       [--tolerance INT] [-u] [-@ N] [-T ref.fa] [--no-PG] in.bam
```

- **`fastq`** — splits reads into `-1`/`-2`, with `-s` for singletons and `-0`
  for orphans (paired records that are neither READ1 nor READ2). `--fasta` drops
  the quality lines, `-N` appends the CASAVA `/1` `/2` suffixes, `--collate`
  groups mates first when the input is not name-sorted. Flag 0x10 reverses
  both sequence orientation and quality order, including on unmapped reads.
  Missing quality is rendered as `B` (Phred 33) like samtools fastq.
- **`import`** — FASTQ to unaligned BAM. `-s` fills `@RG SM`, `-g` the
  read-group ID (default `1`), `-C` parses the CASAVA suffix and pulls the
  barcode into a `BC` tag.
- **`calmd`** — recomputes MD and NM against the reference (a positional
  argument here, indexed with `.fai`). The default follows SAMtags. Only
  equal A/C/G/T bases and explicit query `=` count as matches. For samtools
  1.25 behavior, `--samtools-compat` also matches identical non-N ambiguity
  codes such as R/R. `-b` writes BAM. `-e` (`--use-equals`) replaces matching
  aligned bases in SEQ with `=` using the selected profile. Inserted and
  soft-clipped bases and QUAL are unchanged. The former placeholder spelling
  `--extended-baq` is rejected. This command does not adjust BAQ.
- **`ampliconclip`** clips the read's 5' end by default with a tolerance
  of 5 bases. Use `--both-ends`, `--tolerance N` and `--strand` (BED6) to
  adjust matching. The primer index accepts arbitrary input order.
  `--hard-clip` trims SEQ and QUAL and removes invalid MM, ML and MN tags.
  Output is marked unsorted because clipping can shift POS.

## Library use

```rust
use kira_bam::{BamReader, BamWriter};
use kira_bam::types::OutputFormat;

let mut reader = BamReader::open("in.bam")?;
let mut writer = BamWriter::create(Some("out.bam"), reader.header().clone(), OutputFormat::Bam)?;
writer.write_header()?;
let mut rec = kira_bam::io::Record::default();
while reader.read_record_buf(&mut rec)? {
    writer.write_record_buf(&rec)?;
}
writer.finish()?;
```

The public header and record types use `noodles-sam` 0.96. Rust callers
that also depend on noodles directly must use compatible versions or pass
SAM, BAM or CRAM through the streaming interface.

File outputs from `BamWriter::create` become visible at their destination
after `finish()`. For embedded sorting, the in-memory API can run inside a
caller-owned Rayon pool via `ThreadPool::install`. The CLI creates a local
sort pool from `-@`.

For paired reads with incomplete mate metadata, `sort_and_markdup_in_memory`
can reconstruct the missing information from uniquely identified primary
mates in the slice. An unresolved mapped mate requires complete tags.
Use `mark_duplicates_in_memory_strict` for the CLI input contract.
`calmd::run_with_profile` selects the ambiguity rules explicitly.
The existing `CalmdArgs.extended_baq` field now implements `-e`.
`fixmate::run_with_profile` exposes the mate compatibility mode.

Use `io::try_encode_records_into` for all-or-error batch encoding. Rejections
return `RecordEncodeError` with the read name and underlying error. The
legacy `encode_records_into` returns a buffer and a rejection count for
existing callers. Check that count before publishing a batch. For explicit
record recovery use `io::RecordWriter` with `RecordPolicy::SkipInvalid`.

The CLI selects BAQ automatically. Library callers set `MpileupArgs.baq`
explicitly and can use `mpileup::run_with_orphans`. See also
`consensus::run_with_mode`, `coverage::run_with_policy`,
`depth::run_with_span_zeros`, `markdup::run_with_memory` and
`cli::args::index::AUTO_DEPTH`. Rust callers constructing amplicon argument
structs or `PileupObs` directly must account for their new fields.

## Tests

Unit tests (including a `proptest` that pins the AVX2 quality-sum to its scalar
reference across the full byte domain) run with a plain `cargo test`.

The CI compatibility job builds samtools 1.25 and its bundled HTSlib
from a checksum-pinned archive. It verifies both versions and requires the
external comparisons to run. To reproduce the matrix locally, run

```bash
KIRA_BAM_SAMTOOLS=/path/to/samtools cargo test --locked --workspace --tests -- --nocapture
```

Without that variable, local tests can skip the external comparisons.
The matrix checks mate fields and tags, duplicate flags per read end,
all 240 BAM query/reference code combinations for MD/NM, depth at each
position, pileup markup and qualities, FASTQ sequence and quality orientation,
and BED columns. It compares indexed BAI/CSI queries with a sequential scan,
resolves merged reads to their reference and read group, and compares
library and CLI sorting and duplicate marking across thread counts,
memory budgets and temporary runs.

CRAM tests cross-decode both writers using a local reference. They compare
stored auxiliary fields independently of order. CRAM omits unmapped MAPQ, which both readers report as zero.
The current noodles encoder can expose duplicate identical RG values in
samtools output. The comparison accepts identical copies only. To retain
MD/NM when transferring files from samtools, encode with
`--output-fmt-option store_md=1 --output-fmt-option store_nm=1`.
The native reader returns stored tags and does not synthesize omitted MD/NM.

An optional `KIRA_BAM_FIXTURES=/path/to/bams` folds a directory of real-world
BAMs into the `view`/`flagstat` comparisons.

## Continuous integration and releases

[CI](.github/workflows/ci.yml) checks pull requests, merge queues and pushes
to `main`, `master` and `dev`. Run it manually from GitHub Actions to check
another branch. It validates the workflows and release checks, runs rustfmt
and Clippy, and tests stable Rust on Linux, macOS and Windows. Linux also
tests Rust 1.95, builds documentation, runs the samtools matrix and verifies
the crate with `cargo publish --dry-run`.

[The RustSec audit](.github/workflows/audit.yml) runs during CI and daily
at 04:17 UTC. It checks the committed `Cargo.lock` against the current
RustSec advisory database, including advisories with CVE identifiers.
Vulnerabilities, unsound dependencies and yanked versions fail the job.
To repeat the check locally with cargo-audit installed, run

```bash
cargo audit --file Cargo.lock --deny unsound --deny yanked
```

### One-time Trusted Publishing setup

1. Create the GitHub Actions environment `crates-io` in
   [repository settings](https://github.com/ARyaskov/kira-bam/settings/environments).
   Restrict deployments to release tags and protect tag creation with a
   repository ruleset. Add required reviewers if releases need approval.
2. In the [kira-bam settings on crates.io](https://crates.io/crates/kira-bam/settings),
   add a GitHub [Trusted Publisher](https://crates.io/docs/trusted-publishing)
   with owner `ARyaskov`, repository `kira-bam`, workflow filename
   `publish.yml` and environment `crates-io`. Use the filename alone.
   No long-lived crates.io secret is needed.

### Publishing a version

Update the package version in `Cargo.toml` and commit the matching
`Cargo.lock`. Push a version tag such as `v0.6.2` or `0.6.2`, or publish a
GitHub Release with that tag. Either event starts [publication](.github/workflows/publish.yml).
Prerelease tags must match the full crate version, including the suffix.
Pushing a matching tag can publish the crate before a GitHub Release exists.

The workflow checks the tag, skips versions already in the registry
(including yanked versions) and runs the full CI workflow on the tagged
revision. Only the final job can request an OIDC token. It checks the
registry again after any approval and passes a short-lived token only to
Cargo. To retry a failed publication, rerun the workflow for the same tag.

## License

MIT.
