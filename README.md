# ASTRA

**Algorithm for Super-Regulatory Elements Through Rank-based Assignment**

ASTRA (formerly `rose-ng`) is an independent, Python-native reimplementation of
the [ROSE](https://github.com/stjude/ROSE) (Rank Ordering of Super-Enhancers)
workflow. It keeps ROSE's outputs and statistical definitions, but removes the
most common failure modes and the main performance bottlenecks:

- automatically harmonises chromosome names across **BAM, BED/GFF peaks and the
  annotation** (`chr1`/`1`, `chrM`/`MT`/`M`, `Chr1`, etc.);
- supports UCSC refGene tables **and Ensembl GTFs**, with built-in metadata for
  **pig, cow, sheep and rat** (`-g pig`, `-g cow`, `-g sheep`, `-g rat`, plus
  aliases such as `porcine`, `bovine`, `Sus_scrofa`, `ARS-UCD2.0`, `GRCr8`);
- does **not** rewrite BAM files;
- quantifies each BAM/chromosome in one streaming pass instead of spawning
  `samtools view` for every region;
- gene mapping is indexed instead of being quadratic in the number of regions;
- validates inputs (BAM index, contig lengths, peak coordinates, annotation
  columns) and fails with actionable messages;
- writes a log and a JSON manifest for every run;
- requires **no R, no bedtools and no shell wrapper**; Python + pysam + numpy +
  matplotlib are sufficient.

The algorithm and output formats are intentionally compatible with the original
ROSE (`ROSE_main.py`, `ROSE_callSuper.R`, `ROSE_geneMapper.py`).

Command compatibility: the new command is `astra`; the former `rose-ng` command
remains installed as an alias, and the legacy `ROSE_NG_ANNOTATIONS` environment
variable is still accepted. New runs write `<input>.astra.log` and
`<input>.astra.json`.

A detailed critique of the original ROSE implementation, and what ASTRA changes
(or intentionally keeps), is in [`docs/WHY_ASTRA.md`](docs/WHY_ASTRA.md). A review
of ROSE2 and the safe optimizations adopted from it is in
[`docs/ROSE2_REVIEW.md`](docs/ROSE2_REVIEW.md). The benchmark rationale
(including why super-enhancers have no single gold standard) is in
[`docs/BENCHMARK.md`](docs/BENCHMARK.md), and the locked first-submission
analysis plan is in [`docs/ANALYSIS_PIPELINE.md`](docs/ANALYSIS_PIPELINE.md).

## Quick start

```bash
# 1. Create a dedicated environment and install
conda create -n astra -c conda-forge -c bioconda python=3.11 numpy pysam matplotlib pytest pip
conda activate astra
pip install -e .          # from the repository root

# 2. Make annotations available (or use --annotation directly)
python scripts/fetch_refseq.py hg38 hg19 mm10 mm39
# or point to an existing ROSE install:
#   export ASTRA_ANNOTATIONS=/path/to/ROSE-master/annotation

# 3. Validate the inputs and chromosome naming first
astra check -g hg38 \
  -i peaks.bed \
  -r ChIP.bam \
  -c Input.bam

# 4. Run the full pipeline
astra run -g hg38 \
  -i peaks.bed \
  -r ChIP.bam \
  -c Input.bam \
  -o results/ChIP \
  --stitch 12500 --tss 0 --threads 8
```

Output is written directly into `-o results/ChIP`.

For many samples, see [`examples/run_batch_template.sh`](examples/run_batch_template.sh);
it loops over sorted BAMs, finds matching `*_peaks.narrowPeak` files and maps
species prefixes to `-g` keys.

## Inputs

| Input | Requirements |
| --- | --- |
| `-i/--input` | BED (BED3/4/6/12; BED3 gets generated IDs) or GFF/GFF3 peak file. Contig names may use any supported alias. |
| `-r/--rankby` | Coordinate-sorted, indexed BAM used for ranking. |
| `-c/--control` | Optional coordinate-sorted, indexed control/input BAM. Required for `--mode calibrated`. |
| `-b/--bams` | Optional comma-separated extra BAMs to quantify (not used for the cutoff). |
| `-g/--genome` | Genome key: `hg38`, `hg19`, `mm10`, `mm39`, `pig`, `cow`, `sheep`, `rat`, plus aliases/assemblies (`Sus_scrofa`, `ARS-UCD2.0`, `GRCr8`, ...). |
| `--annotation` | Explicit annotation file (UCSC refGene-like table or Ensembl GTF). Overrides `-g` lookup. |
| `--annotation-format` | `auto`, `refseq` or `gtf` (default `auto`). |

Annotation search order:

1. `--annotation`;
2. `--annotation-dir`;
3. `$ASTRA_ANNOTATIONS` (a path-separated list is supported);
4. `<repo>/annotations/<genome>_refseq.ucsc` (also `_refseq_clean.ucsc`; an
   Ensembl `<genome>.gtf` is accepted as well);
5. `$ROSE_HOME/annotation`;
6. the sibling `annotation/` folder of an installed `ROSE_main.py` on `PATH`.

`astra` does not bundle genome/annotation files. Human/mouse refGene tables can
be fetched with `scripts/fetch_refseq.py`; Ensembl references are prepared with
`scripts/prepare_reference.py` (see [Multi-species references](#multi-species-references)).
The server already has symlinks for hg38/hg19/mm10/mm39 and pig/cow/sheep/rat in
`annotations/`.

Annotation files are normalised by chromosome token, so `<genome>_refseq.ucsc`
tables with `chr` or without `chr` are both fine.

## Parameters

| Option | Default | Meaning |
| --- | --- | --- |
| `-s, --stitch` | `12500` | Maximum distance for stitching peaks (bp). |
| `-t, --tss` | `0` | TSS exclusion window (bp); `0` disables TSS filtering. |
| `--extension` | `200` | Read extension in the 3' direction (bp), as in `ROSE_bamToGFF -e 200`. |
| `--floor` | `1` | Bases with coverage `<= floor` are ignored. Upstream `ROSE_main.py` hard-codes `-f 1`. |
| `--no-rpm` | off | Do not normalise each BAM to reads per million. |
| `--gene-id` | `refseq` | `refseq` reproduces `ROSE_main.py`'s implicit `ROSE_geneMapper.py -r TRUE`; use `symbol` for gene symbols. |
| `--chrom-prefix` | `auto` | Output chromosome naming: match ranking BAM (`auto`), force `chr`, or force no prefix. |
| `--keep-y` | off | Keep chromosome Y. ROSE drops `chrY` from the ranking table. |
| `--threads` | `1` | Parallel workers for BAM/chromosome quantification. |
| `--force` | off | Allow writing into a non-empty output directory. |
| `--input-format` | `auto` | `bed`, `gff` or auto-detection. |
| `--mode` | `rose` | `rose` keeps the exact ROSE cutoff; `calibrated` adds control-aware Bayesian rank-curve local-FDR calls. |
| `--fdr-threshold` | `0.05` | Local-FDR threshold used to mark calibrated calls. |
| `--element-type` | `enhancer` | Manifest label (`enhancer`, `silencer`, `custom`); the algorithm is mark-agnostic. |
| `--mark` | empty | Optional mark label recorded in the manifest, e.g. `H3K27ac`, `H3K4me3`, `H3K27me3`. |
| `--annotation-format` | `auto` | `refseq`, `gtf` or auto-detection (`.gtf` implies GTF). |
| `--exclude-chroms` | empty | Comma-separated chromosomes to drop before stitching (e.g. `MT` or `chrM`). |
| `--allow-contig-length-mismatch` | off | Continue even when BAM contig lengths disagree (use only for known-compatible files). |

## Chromosome harmonisation

Internally each contig is mapped to a *token*:

- leading `chr` is ignored (case-insensitively);
- `M`, `MT`, `chrM`, `chrMT` are all token `M`;
- matching is case-insensitive.

For example, treatment `chr1`, control `1`, peaks `chr1` and annotation `chr1`
all match. Output naming is taken from the ranking BAM by default:

```text
treatment BAM : chr1   chrM   chrUn_gl000220
control BAM   : 1      MT     1_gl000220v1
peaks BED     : 1      1      ...
annotation    : chr1   chrM   ...
```

All are unified; no BAM is rewritten. The chosen output style can be forced with
`--chrom-prefix chr` or `--chrom-prefix nochr`. BAMs whose contigs map to the
same token (e.g. both `chr1` and `1`) are merged for coverage and reported in
the log/manifest.

Contig lengths are checked between BAMs. A mismatch usually means the BAMs come
from different genome builds and is treated as an error by default.

## Multi-species references

Built-in species metadata (Ensembl release 116):

| key | species | assembly | classic chromosomes |
|---|---|---|---|
| `pig` | *Sus scrofa* | Sscrofa11.1 | 1-18, X, Y, MT |
| `cow` | *Bos taurus* | ARS-UCD2.0 | 1-29, X, Y, MT |
| `sheep` | *Ovis aries* | ARS-UI_Ramb_v3.0 | 1-26, X, Y, MT |
| `rat` | *Rattus norvegicus* | GRCr8 | 1-20, X, Y, MT |

```bash
astra check -g pig -i peaks.bed -r porcine.bam
astra run   -g bovine -i peaks.bed -r bovine.bam -o results/bovine --threads 8
astra run   -g rat    -i peaks.bed -r rat.bam    -o results/rat    --threads 8
```

GTFs are converted to a UCSC-refGene-like annotation (`txStart = start-1`,
`txEnd = end`, exons retained) and Ensembl GTFs can also be passed directly.
`scripts/prepare_reference.py` builds a reference bundle with a manifest,
symlinks, optional chromosome filtering and optional hisat2/bowtie2 index
building. On the server, references live under:

```text
/disk/user_14/genome/20261015_Multi_species/astra_references/{pig,cow,rat,sheep}/
```

Pig/cow/rat have genome FASTA, GTF and both aligner indexes; sheep currently has
the annotation only (no sheep BAMs in the current project). Details, provenance
and the bovine validation are in
[`docs/MULTI_SPECIES.md`](docs/MULTI_SPECIES.md).

## Outputs

The naming follows the original ROSE conventions.

```text
<out>/
├── gff/
│   ├── <input>.gff
│   └── <input>_12.5KB_STITCHED.gff            (or _TSS_DISTAL with --tss)
├── <input>_12.5KB_STITCHED_REGION_MAP.txt
├── <input>_AllStitched.table.txt
├── <input>_SuperStitched.table.txt
├── <input>_Stitched_withSuper.bed
├── <input>_SuperStitched.bed                   (convenience 4-column BED: chrom, start, end, name)
├── <input>_Plot_points.png
├── <input>_AllStitched_REGION_TO_GENE.txt
├── <input>_AllStitched_GENE_TO_REGION.txt
├── <input>_SuperStitched_REGION_TO_GENE.txt
├── <input>_SuperStitched_GENE_TO_REGION.txt
├── <input>_Calibrated.table.txt              (only with --mode calibrated)
├── <input>.astra.log
└── <input>.astra.json                        (parameters, stats, manifest)
```

`<input>` is the peak filename without its final `.bed`/`.gff` extension (and
without `.gz` for compressed peak files). The large intermediate
`mappedGFF/*_MAPPED.gff` files produced by upstream ROSE are intentionally not
written; every quantity needed for the final tables is in the region map and
tables.

The table format, `stitchedPeakRank`, `isSuper`, UCSC track file, hockey-stick
plot, and gene tables follow ROSE's formats. `astra` adds a 4-column BED
super-enhancer convenience file, the log and the JSON manifest. In
`_Plot_points.png` the x-axis runs from weak to strong signal (as in
`ROSE_callSuper.R`); `*Stitched.table.txt` remains ordered by rank
(strongest first).

## Calibrated mode (control-aware local FDR)

The default `--mode rose` is the exact ROSE behavior. With a control BAM, an
optional calibrated mode adds a model-based uncertainty summary without
changing the ROSE tables:

```bash
astra run -g hg38 \
  -i peaks.bed -r ChIP.bam -c Input.bam \
  --mode calibrated --fdr-threshold 0.05 \
  -o results/ChIP_calibrated
```

`--mode calibrated` requires `--control`. It models the descending rank-signal
curve as a two-segment linear change-point model (super tail + typical body).
The posterior over the breakpoint gives:

- posterior median cutoff and 90% credible interval;
- `posterior_probability` that a region is in the super tail;
- `local_fdr` (1 − posterior probability);
- `isSuper_calibrated` at `--fdr-threshold`.

The model uses the control-subtracted ROSE rank signal. `--element-type` and
`--mark` are metadata only: the same rank-based machinery can be used for
H3K27me3-defined super-silencers or other super-regulatory elements. The same
interface supports H3K27ac super-enhancers and H3K27me3 super-silencers.

The calibrated table is `<input>_Calibrated.table.txt`; ROSE-mode files and
their `isSuper` column remain unchanged. The statistical model and its
limitations are documented in [`docs/CALIBRATION.md`](docs/CALIBRATION.md).

### H3K27me3 interface

The same engine works for other element types when supplied with the
corresponding component peaks and mark BAM. For example, for H3K27me3-defined
super-silencers:

```bash
astra run -g hg38 \
  -i silencer_components.bed \
  -r H3K27me3.bam -c Input.bam \
  --mode calibrated --fdr-threshold 0.05 \
  --element-type silencer --mark H3K27me3 \
  -o results/SS
```

The output files keep their ROSE-compatible names; `--element-type` and
`--mark` record the intended interpretation.

## Algorithm and compatibility notes

`astra` was designed to reproduce ROSE, not merely approximate it:

1. **Stitching** uses the same half-open/window logic as
   `LocusCollection.stitchCollection` and reproduces region IDs such as
   `85_peak_24065_lociStitched`.
2. **Read density** matches `ROSE_bamToGFF.py -f 1 -e 200 -r -m 1`:
   mapped alignments (including secondary/supplementary reads) are considered;
   CIGAR `N` alignments are skipped; reads are extended 200 bp in their 3'
   direction; per-base coverage over `start+1 .. end-1` is summed after
   filtering bases with coverage `<= floor`; density is rounded to four decimals
   and multiplied by the region length; each BAM is RPM-normalised using its
   mapped-read count.
3. **Search-window semantics**: upstream fetches reads overlapping the alignment
   interval `[start-200, end+200]`. `astra`'s whole-chromosome coverage pass
   includes a rare extra read near a window boundary when soft clips/insertions
   make the query length longer than the reference span. Those affected regions
   are detected and recomputed with the original inclusion rule, so results are
   identical.
4. **Cutoff**: the Python implementation is a direct port of R's
   `optimize()`/Brent loop and `numPts_below_line()`, including R's truncating
   numeric indexing. It reproduces the ROSE cutoff to the last printed decimal.
5. **Gene mapping** reproduces `ROSE_geneMapper.py`'s TSS collection ordering,
   transcript overlap order, closest-gene tie handling (including the original
   `-r TRUE` default), and RefSeq-ID selection for shared gene symbols.
6. **TSS rules**: `ROSE_main.py`'s upstream quirks are retained for
   reproducibility, including replacing a stitched region with original peaks
   when it overlaps more than two distinct gene symbols near its ends.
7. **Chromosome Y** is dropped from the final ranking by default, as upstream
   does. This now works for both `chrY` and `Y` naming.
8. **Calibrated mode** is optional and additive: it fits a Bayesian two-segment
   rank-curve change-point model to the control-subtracted signal and writes a
   separate `_Calibrated.table.txt`. It does not alter the ROSE-mode tables or
   `isSuper` column.

The original ROSE scripts can be run in parallel with `astra` on the same
inputs; the tables, super-enhancer calls and gene tables should agree.

## Validation

The workflow was validated against an existing `ROSE_main.py` run on the
GSE172116 macrophage H3K4me3 dataset (two BAMs, ~117-120 million reads each,
46,088 peaks):

- 16,341 stitched regions (16,322 after chromosome-Y removal) — exact region
  IDs and coordinates;
- all per-region treatment/control signals and all stitched ranks — exact;
- cutoff `7471.402`, 1,150 super-stitched regions — exact;
- `AllStitched`/`SuperStitched` gene outputs — identical;
- runtime on the same server: **~1–2 minutes** versus roughly **2.5 hours** for
  upstream `ROSE_main.py` (most of the saving is gene mapping and the
  per-region `samtools` calls).

The new multi-species reference and no-chr path was validated on the existing
bovine `bovine_IVF_Bl` sample from the multi-species project. The old
`ROSE_main.py` run reported zero for every signal (a no-chr mappedGFF/table
mismatch) and crashed in gene mapping; astra produced 23,764 stitched regions,
74 super-enhancers, and matching densities for all 23,763 non-MT regions. A
mitochondrial region that old `samtools view MT:-85-16439` missed (negative
search start) is also rescued. **However, that MT region has a 6.1M signal and
dominates the max-based ROSE cutoff:** excluding MT raises the count from 74 to
915. This is a CUT&RUN mitochondrial-outlier effect, not primarily an
input-control effect (no matching input/control BAMs exist in this project;
on the human validation data, dropping the control changes 1,150 to 905).
Use `--exclude-chroms MT` for nuclear H3K4me3 super-enhancers. See
[`docs/MULTI_SPECIES.md`](docs/MULTI_SPECIES.md).

The repository's test suite covers chromosome aliases, BED/GFF/GTF parsing,
Ensembl-to-refGene conversion, species aliases, stitching, TSS filtering,
R-compatible cutoff, coverage extension/floor, soft-clip boundary handling, gene
mapping, and an end-to-end run with mixed BAM/peak chromosome naming. A detailed
comparison is in [`docs/VALIDATION.md`](docs/VALIDATION.md).

```bash
pytest
```

## Performance and memory

Quantification is parallelised over **(BAM × chromosome)** tasks. Each task
stores one coverage array for the chromosome (an `int32` array when the BAM has
fewer than 2 billion mapped reads, `int64` otherwise), so memory per worker is
about `4 × chromosome length` bytes in the normal case (about 1 GB for human
chr1). Region sums are accumulated in `int64`; no second full-length prefix
array is kept. Use `--threads 4` to `8` on a typical 32-64 GB node; the server
used for validation had ample memory. Gene mapping and the final tables are
single-process and fast.

## Limitations

- BAM input must be coordinate-sorted and indexed (`.bai`/`.csi`). CRAM input
  is not currently supported.
- Gene mapping requires a transcript-level annotation: a UCSC refGene-like
  table (`name`, `chrom`, `strand`, `txStart`, `txEnd`, `name2`) or an Ensembl
  GTF. Peak files may be BED or GFF; GFF3 gene annotations are not currently
  supported. Different annotation snapshots can produce different gene
  assignments; pin the annotation file used in a project if exact
  reproducibility matters.
- The default `--gene-id refseq` is deliberate: `ROSE_main.py` calls geneMapper
  with `-r TRUE`. Use `--gene-id symbol` for gene symbols.
- The TSS multi-gene rule is inherited from upstream and is intentionally not
  changed; use `--tss 0` (the default) if you do not need promoter filtering.
- `--keep-y` is offered as a convenience, but keeping Y differs from upstream.
- No `mappedGFF/` intermediates are written.
- Calibrated local FDR is based on a two-segment rank-curve model and requires
  a control BAM.

## Development

```bash
pip install -e ".[test]"
pytest -q
```

The CI workflow runs on Python 3.9-3.11. The code is pure Python and the test
suite creates tiny BAM/annotation fixtures at runtime, so no large test data are
committed.

## License

MIT. The original ROSE licence and attribution are included in
[`LICENSE.ROSE.txt`](LICENSE.ROSE.txt).
