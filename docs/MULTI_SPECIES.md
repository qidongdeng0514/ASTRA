# Multi-species references (pig, cow, sheep, rat)

astra now supports Ensembl-derived references in addition to the original
human/mouse UCSC refGene tables.

## Built-in species

| key | species | assembly | Ensembl release | classic chromosomes | server status |
|---|---|---|---|---|---|
| `pig` | *Sus scrofa* | Sscrofa11.1 | 116 | 1-18, X, Y, MT | annotation + genome + indexes |
| `cow` | *Bos taurus* | ARS-UCD2.0 | 116 | 1-29, X, Y, MT | annotation + genome + indexes |
| `sheep` | *Ovis aries* | ARS-UI_Ramb_v3.0 | 116 | 1-26, X, Y, MT | annotation only; genome/index not prepared |
| `rat` | *Rattus norvegicus* | GRCr8 | 116 | 1-20, X, Y, MT | annotation + genome + indexes |

Aliases are accepted, for example:

```text
pig     <- porcine, Sus_scrofa, sscrofa11.1
cow     <- bovine, cattle, ARS-UCD2.0, Bos_taurus
sheep   <- ovine, Ovis_aries, ARS-UI_Ramb_v3.0
rat     <- Rattus_norvegicus, GRCr8
```

Existing human/mouse aliases (`human` -> hg38, `mouse` -> mm39) also work.

## Server location

Reference bundles are in:

```text
/disk/user_14/genome/20261015_Multi_species/astra_references/
├── registry.tsv
├── registry.json
├── README.md
├── pig/   pig_refseq.ucsc, manifest.json, genome.fa, annotation.gtf, index symlinks
├── cow/   ...
├── rat/   ...
└── sheep/ sheep_refseq.ucsc, manifest.json, annotation.gtf (GTF only)
```

The astra search directory contains symlinks:

```text
/disk/user_14/soft/astra/annotations/
  pig_refseq.ucsc, cow_refseq.ucsc, rat_refseq.ucsc, sheep_refseq.ucsc
  hg38_refseq.ucsc, hg19_refseq.ucsc, mm10_refseq.ucsc, mm39_refseq.ucsc, ...
```

Therefore no extra option is needed:

```bash
astra check -g pig  -i peaks.bed -r porcine.bam
astra run   -g cow  -i peaks.bed -r bovine.bam  -o results/bovine --threads 8
astra run   -g rat  -i peaks.bed -r rat.bam     -o results/rat --threads 8
```

## Annotation from Ensembl GTF

Ensembl GTFs are 1-based inclusive. astra converts them to the UCSC/ROSE
convention:

```text
GTF start, end (1-based inclusive) -> txStart = start - 1, txEnd = end
transcript_id                     -> name
gene_name (fallback gene_id)      -> name2
exons                             -> exonCount/exonStarts/exonEnds (0-based)
```

The resulting `<species>_refseq.ucsc` is a UCSC-refGene-like table that works
with astra (and with the original ROSE gene mapper). The `name` column is the
Ensembl transcript ID; the gene symbol is `name2`. The default
`--gene-id refseq` therefore gives Ensembl transcript IDs in REGION_TO_GENE
(matching ROSE_main's historical behaviour); add `--gene-id symbol` when you
prefer gene symbols there. GENE_TO_REGION always uses gene symbols.

Internally astra can also read an Ensembl GTF directly:

```bash
astra run --annotation /path/to/annotation.gtf --annotation-format auto ...
```

Only classic chromosomes from the species registry are kept by default.
Chromosome matching is token-based, so GTF/FASTA/BAM naming differences such as
`1` vs `chr1`, `MT` vs `chrM` are handled by astra's normal chromosome
harmonisation.

## Preparing or updating a reference

The repository ships `scripts/prepare_reference.py`:

```bash
# Existing filtered genome/GTF and existing indexes:
python scripts/prepare_reference.py --species cow \
  --gtf /path/Bos_taurus.ARS-UCD2.0.116.chr.gtf \
  --fasta /path/Bos_taurus_1_29_XYMT.fa \
  --hisat2-index /path/hisat2_index \
  --bowtie2-index /path/bowtie2_index \
  --out-dir /path/astra_references/cow

# Annotation only from Ensembl (downloads the GTF):
python scripts/prepare_reference.py --species sheep --download gtf \
  --out-dir /path/astra_references/sheep

# Full download + canonical filtering + both aligner indexes:
python scripts/prepare_reference.py --species sheep --download both --filter \
  --build-indexes --threads 30 --out-dir /path/astra_references/sheep
```

Each bundle gets a `manifest.json` recording species/assembly, Ensembl release,
classic chromosomes, file paths, annotation SHA256, transcript/gene counts and
index directories. Symlinks named `genome.fa`, `annotation.gtf`,
`hisat2_index`, `bowtie2_index` are created when the corresponding files exist.

The `--download both --filter --build-indexes` sheep command is intentionally not
run yet on the server: only the sheep annotation has been prepared, because no
sheep BAMs are present in the current project. The command above is ready when
sheep data are needed.

## Validation on the multi-species project

The existing bovine ROSE run (`bovine_IVF_Bl`) produced all-zero signals even
though the BAM had 52,217,591 mapped reads. Two upstream ROSE issues were found:

1. **no-chr mappedGFF mismatch**: for a BAM whose contigs are `1`, `2`, ...,
   `ROSE_bamToGFF.py` adds a `chr` prefix to the mapped-GFF locus lines while
   the stitched region table uses the original no-chr names. ROSE then fails to
   match mapped regions and writes `0` for every signal.
2. **negative search start**: for a region near a contig start (the mitochondrial
   region `MT:115-16239`), `samtools view MT:-85-16439` fails and returns no
   reads; old ROSE therefore reports zero for that region.

With the new cow annotation, astra on `bovine_IVF_Bl` produced:

- 23,764 stitched regions and **74 super-stitched regions**;
- all 23,763 non-MT region densities matched the old upstream mappedGFF to
  machine precision;
- the MT region is rescued (old `samtools` negative start returned zero; new
  density `378.6407`);
- gene mapping completes (the old run crashed with `IndexError` after the
  all-zero signals).

### Why are only 74 super-enhancers called?

The MT region is a massive outlier: signal `6,105,202.6` versus the next-highest
region `209,333.3` (29x). ROSE's cutoff line uses
`slope = (max - min) / n`, so this single mitochondrial value inflates the slope
and raises the cutoff from `15,996.9` to `43,766.6`. The result is 74 instead of
915 super-enhancers.

Recomputing the same astra result with MT removed gives:

```text
all chromosomes : n=23,764  cutoff=43,766.6115  super=74
--exclude-chroms MT : n=23,763  cutoff=15,996.9095  super=915
```

For nuclear H3K4me3/CUT&RUN super-enhancer analysis, mitochondrial peaks are
usually excluded. `astra` now warns when a mitochondrial region dominates the
distribution and supports:

```bash
astra run -g bovine -i peaks.bed -r bovine.bam \
  --exclude-chroms MT -o results/bovine_noMT --threads 8
```

The 74-vs-915 difference is **not primarily caused by the missing input/control
BAM**. There is no matched input/IgG BAM in this project; adding one would change
the cutoff and could refine the calls, but the dominant effect here is the
unfiltered MT outlier. For context, on the human validation dataset, omitting
the control recomputes 1,150 super-enhancers as 905 (about a 21% change), much
smaller than the bovine MT effect (74 -> 915, about 12x). The same MT check is
worth doing for the pig/rat CUT&RUN samples.

`astra check` also passed for one pig BAM/peak set and one rat BAM/peak set
using the new annotations. Sheep annotation was built from the Ensembl release
116 GTF (`ARS-UI_Ramb_v3.0`) but no sheep genome/aligner index was prepared.
