![Status: Under development](https://img.shields.io/badge/Status-Under%20development-ff6600.svg)
[![CI](https://github.com/tseemann/phastaf/actions/workflows/CI.yml/badge.svg)](https://github.com/tseemann/phastaf/actions/workflows/CI.yml)
[![GitHub release (latest by date)](https://img.shields.io/github/v/release/tseemann/phastaf)](https://github.com/tseemann/phastaf/releases)
[![License: GPL v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
![Don't judge me](https://img.shields.io/badge/Language-Perl_5-steelblue.svg)
[![Bioconda Downloads](https://img.shields.io/conda/dn/bioconda/phastaf.svg)](https://anaconda.org/bioconda/phastaf)

# phastaf

Identify phage regions in bacterial genomes for masking purposes

## Introduction

<img src="phastaf-logo.jpg" alt="phastaf logo" width="456" align="right" />

Prophages (bacteriophages integrated into bacterial chromosomes) are mobile
genetic elements that frequently integrate, excise, move between genomic loci,
and undergo rapid horizontal gene transfer and homologous recombination.
Because prophages evolve independently of vertical clonal inheritance — and
often exist in multiple similar copies within the same genome — they are a
major source of noise in reference-based bacterial SNP-calling and
phylogenomic pipelines. Short reads can mis-map across homologous phage
sequences, while recent recombination or phage acquisition introduces dense
clusters of polymorphic sites that inflate pairwise SNP distances, create
false-positive variant calls, and distort phylogenetic trees and outbreak
transmission analyses.

Masking prophage regions on the reference genome before or during core-genome
SNP calling (for example with `snippy-core --mask` or `bedtools maskfasta`)
helps eliminate these artefacts and produces cleaner, more accurate
phylogenies. However, full-featured prophage annotation servers are often slow,
web-only, or difficult to automate in local high-throughput workflows when all
you need are approximate coordinates for masking.

`phastaf` is a fast, lightweight command-line tool built specifically for this
purpose. It converts your input genome (FASTA, GenBank, or GFF) with
`any2fasta`, searches it against a compact phage protein database using
`diamond blastx`, and merges nearby hits with `bedtools merge` to output a
standard BED file (`phage.bed`) ready to plug straight into your SNP-calling
pipeline.

## Quick Start

```bash
% head -n 4 contigs.fna
>AE004092.2 Streptococcus pyogenes M1 GAS, complete genome
TTGTTGATATTCTGTTTTTTCTTTTTTAGTTTTCCACATGAAAAATAGTTGAAAACAATAGCGGTGTCCC
CTTAAAATGGCTTTTCCACAGGTTGTGGAGAACCCAAATTAACAGTGTTAATTTATTTTCCACAGGTTGT
GGAAAAACTAACTATTATCCATCGTTCTGTGGAAAACTAGAATAGTTTATGGTAGAATAGTTCTAGAATT

% phastaf contigs.fna > phage.bed

% cat phage.bed
AE004092.2	529586	570503	370.1
AE004092.2	778519	821003	370.2
AE004092.2	1189119	1222648	370.3
AE004092.2	1773338	1786887	370.4
```

Use `--outfmt` to write phage regions to stdout as `bed` (default), `gff` (GFF3), or `fasta` (extracted DNA sequences); logging messages are written to stderr:

```bash
% phastaf --outfmt gff contigs.fna > phage.gff
% phastaf --outfmt fasta contigs.fna > phage.fasta
```

## Options

| Option | Default | Description |
|---|---|---|
| `--help` | | Print usage and option summary, then exit. |
| `--version` | | Print `phastaf` version and exit. |
| `--check` | | Check that required dependencies (`any2fasta`, `bedtools`, `diamond`, `sort`) are installed and print their versions, then exit. |
| `--updatedb` | `OFF` | Download the latest PHASTEST prophage protein FASTA and format it with `diamond makedb` into `--db` (default `db/phastaf.dmnd`), then exit. |
| `--keepfiles` | `OFF` | Preserve the temporary working directory containing intermediate files (`contigs.fna`, `diamond.coords`, `diamond.coords.bed`, etc.) after exiting and log its path to stderr. |
| `--outfmt STR` | `bed` | Output format written to stdout: `bed` (0-based BED), `gff` (1-based GFF3), or `fasta` (extracted DNA regions via `bedtools getfasta`). |
| `--db PATH` | `db/phastaf.dmnd` | Path to the DIAMOND database (`.dmnd`) of phage proteins. |
| `--cpus N` | `1` | Number of CPU threads for `diamond` (`0` uses all available CPU cores). |
| `--minid N` | `40` | Minimum percentage amino-acid identity (`0`–`100`) for DIAMOND hits. |
| `--igff N` | `5000` | Intergenic fuzz factor (bp): maximum distance between adjacent distinct hit loci merged into a single phage region by `bedtools merge -d`. |
| `--mingenes N` | `8` | Minimum number of distinct phage hit loci required to report a cluster (clusters covering ≥50% of a short contig are also retained at `ceil(0.5 × mingenes)` hits). |
| `--edge N` | `1000` | Rescue truncated prophage clusters within `N` bp of a contig start or end at `ceil(0.6 × mingenes)` hits (`0` disables contig-edge rescue). |
| `--flank N` | `0` | Extend each reported phage region by `N` bp on both ends (clamped to contig bounds and re-merged if overlapping). |

See [BENCHMARKING.md](BENCHMARKING.md) for the 78-genome Philympics evaluation used to select these defaults.

## Installation

```bash
conda install -c conda-forge -c bioconda phastaf
phastaf --check
```
Learn more about [Bioconda](https://bioconda.github.io/).

## Updating the database

To download and format the latest [PHASTEST](https://phastest.ca/) prophage protein database (or rebuild the database for your installed `diamond` version):

```bash
phastaf --updatedb
```

Or save to a custom location with `--db`:

```bash
phastaf --updatedb --db /path/to/phastaf.dmnd
phastaf --db /path/to/phastaf.dmnd contigs.fna > phage.bed
```

## Alternatives

If you need higher accuracy, precise prophage boundary demarcation, or full phage annotation, consider these more feature-rich tools:

* [geNomad](https://github.com/apcamargo/genomad) — fast, accurate provirus and plasmid detection using marker protein profiles and a neural network
* [PhiSpy](https://github.com/linsalrob/PhiSpy) — prophage finder combining homology and sequence-composition features (requires GenBank input)
* [PhageBoost](https://github.com/ku-cbd/PhageBoost) — fast, database-free machine-learning prophage detector for bacterial WGS pipelines
* [DEPhT](https://github.com/chg60/DEPhT) — fast CLI prophage finder with boundary refinement
* [PIDE](https://github.com/chyghy/PIDE) — ESM-2 protein language model prophage island detector
* [PHASTEST](https://phastest.ca/) — web server and local Docker pipeline for detailed prophage annotation and visualization
* [Gubbins](https://github.com/nickjcroucher/gubbins) / [ClonalFrameML](https://github.com/xavierdidelot/ClonalFrameML) — statistical recombination/phage masking directly from core-genome alignments

## Feedback

Please file questions, bugs or ideas 
to the [Issue Tracker](https://github.com/tseemann/phastaf/issues)

## License

[GPLv3](https://raw.githubusercontent.com/tseemann/phastaf/master/LICENSE)

## Citation

T.Seemann et al., _Phastaf_ **Github** https://github.com/tseemann/phastaf

## Authors

* [Torsten Seemann](https://github.com/tseemann)
* [Jake Lacey](https://github.com/JA-Lacey)
* [Sharif Shaaban](https://github.com/SharifShaaban)
* [Federica Palma](https://github.com/fedex88)
* Rebecca Ji Bengtsson
* [Nabil-Fareed Alikhan](https://github.com/happykhan)
* [Carlus Deneke](https://github.com/crarlus)
