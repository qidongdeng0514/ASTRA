# Validation against upstream ROSE

## Dataset

- GSE172116 macrophage MDM H3K4me3 ChIP-seq and matched input.
- Two BAMs: 117,589,430 and 119,609,947 mapped alignments.
- 46,088 MACS2 peaks (BED6, `chr` naming).
- Genome build: hg38; annotation: `hg38_refseq.ucsc`.
- Parameters: `--stitch 12500 --tss 0 --extension 200 --floor 1` (ROSE defaults).
- Upstream reference output produced by `/disk/user_14/soft/ROSE/ROSE-master/bin/ROSE_main.py`.

## Results compared

| Output | Upstream rows | astra rows | Match |
| --- | ---: | ---: | --- |
| stitched GFF | 16,341 | 16,341 | exact (including chrY, as upstream writes GFF before Y filtering) |
| peak GFF | 46,088 | 46,088 | exact |
| region map | 16,322 | 16,322 | exact |
| AllStitched table | 16,322 | 16,322 | exact |
| SuperStitched table | 1,150 | 1,150 | exact |
| AllStitched REGION_TO_GENE | 16,322 | 16,322 | exact |
| AllStitched GENE_TO_REGION | 19,878 | 19,878 | exact |
| SuperStitched REGION_TO_GENE | 1,150 | 1,150 | exact |
| SuperStitched GENE_TO_REGION | 4,017 | 4,017 | exact |
| Stitched_withSuper.bed data rows | 17,472 | 17,472 | exact |

`exact` means line-for-line equality after excluding comments/track headers; the two
tools produce the same numeric values, row order and ranks.

- Cutoff: `7471.402`
- `stitchedPeakRank` tie order: reproduced (R's `ties.method="first"` gives the
  later region-map row the better rank; see `order_by_rank_vector`).
- Super-enhancers: 1,150.
- The one historical soft-clip boundary difference was traced to a read whose
  alignment ended 2 bp before `samtools`' search window, while its 2-bp insertion
  let the naive genome-wide coverage reach one extra base. Tables were exact
  after adding the original search-window inclusion rule for candidate regions.

## Runtime

- Upstream `ROSE_main.py`: mapping stage ~36 min, gene mapping ~2 h (the
  upstream AllStitched gene mapper was run at 23:14 and finished at 01:16 on the
  validation machine).
- `astra run --threads 8`: ~76 seconds end-to-end on the same server for the
  same 2 BAMs and 16,322 stitched regions.
- After the 0.3.1 memory optimization: 73.5 seconds on the human validation
  (2 BAMs, 16,322 regions) and 22.7 seconds on bovine no-MT (1 BAM, 23,763
  regions, 8 threads); previously 77.1 and 26.4 seconds. All nine data output
  files were byte-identical after excluding comment/path lines. The coverage
  array is 4 bytes/base (`array('i')`/int32) instead of 8 bytes/base for BAMs
  with fewer than 2 billion mapped reads.
- Calibrated mode on the same human data (8 threads): 67.3 seconds; posterior
  median cutoff `7255.8369` (90% credible interval `7176.68-7322.5688`;
  posterior median breakpoint `k=1251`, expected `1251.4`), with `1225` regions
  at local FDR `<= 0.05`. The ROSE cutoff and ROSE-mode tables were unchanged
  (`7471.4020`, `1150` super-enhancers).

## Unit and integration tests

- `43 passed` in the repository test suite (Python 3.9.19, pysam 0.21.0,
  numpy 1.26.4, matplotlib 3.9.2).
- Tests cover chromosome aliases, BED3/BED4/BED6/GFF parsing, Ensembl GTF
  parsing/conversion, species aliases, stitching/TSS filtering, R-compatible
  cutoff, coverage extension/floor/CIGAR filtering, soft-clip search-window
  edge cases, gene mapping, rank ties, and an end-to-end CLI run with mixed
  `chr1`/`1` naming.

## Multi-species no-chr validation

On the multi-species project's `bovine_IVF_Bl` sample (no-chr BAM/peaks, cow
ARS-UCD2.0 annotation from Ensembl release 116):

- old `ROSE_main.py` produced 0 for every region signal because its mappedGFF
  added `chr` names while the region table used no-chr names;
- old gene mapping failed with `IndexError` because all signals were zero;
- astra produced 23,764 stitched regions and 74 super-enhancers including MT;
- 23,763 non-MT region densities matched the old mappedGFF densities to machine
  precision;
- the MT region `MT:115-16239` is nonzero in astra (density 378.6407) whereas
  old ROSE got 0 because its search interval had a negative start
  (`samtools view MT:-85-16439`);
- **the MT signal (6,105,202.6) is a 29x outlier over the next region
  (209,333.3).** ROSE's max-based slope raises the cutoff from `15,996.9095` to
  `43,766.6115`; excluding MT (`--exclude-chroms MT`) changes the result to
  23,763 regions and **915 super-enhancers**. The missing matching input/control
  is not the primary cause; no input BAM exists in this project, and the MT
  outlier alone explains the 74-vs-915 difference.

`astra check` passed for one pig BAM/peak set and one rat BAM/peak set using
the new annotations. Sheep annotation was built from the Ensembl release 116
`ARS-UI_Ramb_v3.0` GTF; sheep genome/aligner indexes were not prepared because
no sheep BAMs are present.
