# Phirefly

**Hierarchical haplotype phasing for long reads and Hi-C.**

Phirefly combines read-backed SNP observations, a minimum-sum adjacency graph, phaselet compression, and hyperread coupling to phase heterozygous SNPs. Its CFC (Chaotic Feedback Control) sampler searches connected components for low-energy spin assignments, then exports an indexed, phased VCF. Optional Hi-C alignments add contact evidence to the same joint solve.

[![Tests](https://github.com/colindaven/Phirefly/actions/workflows/tests.yml/badge.svg)](https://github.com/colindaven/Phirefly/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> This repository is a fork. Package and upstream issue links still point to the original `wangyf1125/Phirefly` project.

## Table of contents

- [What it does](#what-it-does)
- [Key features](#key-features)
- [Requirements](#requirements)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Command-line interface](#command-line-interface)
- [Hi-C joint phasing](#hi-c-joint-phasing)
- [Output](#output)
- [Examples](#examples)
- [How it works](#how-it-works)
- [Repository layout](#repository-layout)
- [Development](#development)
- [Reproducibility and publication records](#reproducibility-and-publication-records)
- [Documentation](#documentation)
- [License](#license)

## What it does

Phirefly accepts:

- an indexed, coordinate-sorted long-read BAM;
- an indexed, biallelic heterozygous-SNP VCF on the same reference; and
- optionally, an indexed Hi-C BAM.

It produces phased SNP calls in an indexed BGZF-compressed VCF. The workflow is designed for inference without truth data; truth VCFs are used only for separate benchmark evaluation.

## Key features

- End-to-end BAM + heterozygous-SNP VCF to phased VCF workflow
- Read-SNP observation extraction with configurable quality filters and optional quality weights
- MSF backbone construction
- Phaselet and hyperread graph compression
- Hard and soft phaselet bridge models
- CPU and GPU CFC backends
- Joint long-read and Hi-C graph solving
- Component-level minimum-energy candidate selection
- Run manifests with arguments, dependency versions, input identity, and source checksums
- Optional debug graph tables and solver traces
- Truth-based HE/SE benchmarking separated from inference
- Bundled MHC and chromosome 1 examples

## Requirements

- Python **3.10 or 3.11**
- NumPy `<2`
- SciPy
- pysam
- `bgzip` and `tabix` on `PATH`
- Optional solver/evaluation extras:
  - `mindquantum` for CPU/GPU CFC
  - PyTorch for GPU execution
  - matplotlib for plotting support
  - WhatsHap for benchmark support

The released numerical path uses NumPy 1.x and MindQuantum 0.12. The project does not support arbitrary newer Python or NumPy combinations through its package bounds.

## Installation

### Recommended: Conda environment plus pip

The repository ships an environment for Python 3.11:

```sh
unset PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1

conda env create -f environment.yml
conda activate phirefly
python -I -m pip install '.[qaia,benchmark]'

phirefly --version
```

The environment installs Python, NumPy, SciPy, pysam, and htslib. The pip extras install MindQuantum and WhatsHap:

| Extra | Purpose |
| --- | --- |
| `qaia` | MindQuantum CFC CPU/GPU solver support |
| `benchmark` | WhatsHap truth-based evaluation |
| `gpu` | MindQuantum and PyTorch |
| `plot` | matplotlib |
| `test` | pytest and WhatsHap |
| `all` | Combined optional dependencies |

### Editable development installation

```sh
python -I -m venv .venv-phirefly
source .venv-phirefly/bin/activate
python -I -m pip install -e '.[qaia,test]'
phirefly --version
```

An isolated virtual environment still needs `bgzip` and `tabix` available on `PATH`.

### GPU

```sh
python -m pip install '.[gpu]'
```

GPU execution requires a compatible CUDA-enabled PyTorch installation and a configured GPU. It does not silently fall back to CPU:

```sh
phirefly run --backend gpu-float32 \
  --bam reads.bam --vcf het_sites.vcf.gz --sample SAMPLE \
  --region chr20:1-64444167 --out-dir out/chr20-gpu
```

See [docs/install.md](docs/install.md) for historical Conda packages, Bioconda status, package builds, and HPC troubleshooting.

## Quick start

Both inputs must cover the same reference build and sample:

```sh
phirefly run \
  --bam reads.bam \
  --vcf het_sites.vcf.gz \
  --sample SAMPLE \
  --region chr20:1-64444167 \
  --out-dir out/chr20 \
  --backend cpu-float32 \
  --threads 8
```

Check the short help or expose all advanced options:

```sh
phirefly run --help
phirefly run --help-all
```

For a ready-to-run CPU smoke test:

```sh
PHIREFLY_PYTHON="$CONDA_PREFIX/bin/python" \
PHIREFLY_BENCHMARK=1 bash examples/mhc_smoke/run_mhc_smoke.sh out/mhc
```

## Command-line interface

The umbrella command provides several entry points:

| Command | Purpose |
| --- | --- |
| `phirefly run` | Recommended end-to-end BAM-to-VCF pipeline |
| `phirefly extract` | Extract long-read observations and parity information |
| `phirefly msf` | Build the MSF/SNP-backbone solution |
| `phirefly phaselet-qaia` | Run a staged phaselet/hyperread solve |
| `phirefly vcf` | Convert solver output or prepare phased VCF output |
| `phirefly benchmark` | Truth-based HE/SE benchmarking |
| `phirefly hic-qc` | Inspect and summarize Hi-C anchor/support data |

Ordinary workflows should start with `phirefly run`. The staged commands are useful for experts, debugging, and publication reproducibility.

### Important run options

| Option | Default | Meaning |
| --- | --- | --- |
| `--bam` | required | Indexed, coordinate-sorted long-read BAM |
| `--vcf` | required | Indexed biallelic heterozygous-SNP VCF |
| `--sample` | first VCF sample | Sample to phase |
| `--region` | required | One-based inclusive interval, for example `chr1:1-248956422` |
| `--out-dir` | required | New output directory |
| `--hic-bam` | unset | Optional indexed Hi-C BAM for joint solving |
| `--threads` | `1` | BAM extraction workers; separate from solver threads |
| `--backend` | `cpu-float32` | `cpu-float32` or `gpu-float32` |
| `--batch-size` | `100` | CFC candidate batch size |
| `--n-iter` | `1000` | CFC updates per candidate |
| `--seed` | `23` | Random candidate initialization seed |
| `--debug-output` | false | Write detailed graph arrays and tables |
| `--force` | false | Recompute inside an existing directory |
| `--truth-vcf` | unset | Optional truth VCF used only for metrics |

Use a fresh output directory for each configuration. Existing output is protected unless `--force` is supplied. `--force` recomputes but is not a resume mechanism.

All tuning parameters and their defaults are documented in [docs/parameters.md](docs/parameters.md).

## Hi-C joint phasing

Supply a same-sample, same-reference indexed Hi-C BAM:

```sh
phirefly run \
  --bam reads.bam \
  --hic-bam hic.bam \
  --vcf het_sites.vcf.gz \
  --sample SAMPLE \
  --region chr20:1-64444167 \
  --out-dir out/chr20-hic \
  --backend cpu-float32 \
  --threads 8
```

Hi-C anchors require primary, nonduplicate, QC-passing alignments with mapping quality at least 20 and SNP base quality at least 13. Read names are counted once per phaselet pair; paired names ending in `/1` or `/2` are normalized together.

The joint CFC batch solves long-read and contact evidence together. Hi-C can change phaselet orientations and link previously disconnected long-read components. It cannot change the internal SNP orientation already fixed inside a phaselet.

Use `--debug-output` to inspect contact and coupling tables. See [docs/hic.md](docs/hic.md) for filtering, scaling, and interpretation details.

## Output

The first-class result is an indexed phased VCF:

```text
out/chr20/phaselet_qaia/phirefly/alg_CFC/
  phaselet_risk0p45_soft0p75_s0p25/
    phased.component_ps.vcf.gz
    phased.component_ps.vcf.gz.tbi
```

The output directory can also contain:

| File | Purpose |
| --- | --- |
| `run_manifest.json` | Arguments, Python/package versions, input identity, and source SHA256 values |
| `timings.json` | Extraction, MSF, phaselet-solving, and end-to-end timings |
| `qaia_summary.tsv` | Graph and selected-solution summary |
| `config_metrics.tsv` | Complete configuration, graph, and optional benchmark metrics |
| `hic_contacts.tsv` | Debug Hi-C contact anchors |
| `hic_coupling.npz` | Debug Hi-C coupling matrix |
| `logs/solver_trace.tsv` | Optional CFC trace |

The manifest records input path, size, and modification time rather than claiming a content checksum for the BAM or VCF.

## Examples

### MHC smoke test

[examples/mhc_smoke](examples/mhc_smoke) contains staged observations, truth data, checksums, a smoke script, and a small benchmark workflow.

```sh
PHIREFLY_PYTHON="$CONDA_PREFIX/bin/python" \
  PHIREFLY_BENCHMARK=1 bash examples/mhc_smoke/run_mhc_smoke.sh out/mhc
```

This is a useful release smoke test because it includes bundled HG002 truth for HE/SE checks. It does not establish full-genome performance.

### HG002 chromosome 1

[examples/chr1](examples/chr1) contains a full-chromosome staged-input example:

- 565,291 reads
- 168,950 SNPs
- 8,293,236 read-SNP observations
- 1,919 phaselets
- 1,965 hyperreads
- 7,995 unique couplings

```sh
PHIREFLY_PYTHON="$CONDA_PREFIX/bin/python" \
  PHIREFLY_BENCHMARK=1 bash examples/chr1/run_chr1.sh out/chr1-example
```

The staged example rebuilds the graph from observations and runs one CFC batch. It does not measure BAM extraction or recomputation of staged MSF inputs. A complete BAM-to-VCF measurement is shown in [examples/chr1/README.md](examples/chr1/README.md).

## How it works

The main pipeline in [phirefly/pipeline.py](phirefly/pipeline.py) follows this flow:

```text
coordinate-sorted BAM
        |
        v
 indexed heterozygous-SNP VCF ----> observation extraction
                                            |
                                            v
                                     MSF backbone
                                            |
                                            v
                                   phaselet/hyperread graph
                                            |
                                            v
                             CFC candidate sampling
                                            |
                                            v
                       component minimum-energy selection
                                            |
                                            v
                                    indexed phased VCF
```

### 1. Observation extraction

[phirefly/extract](phirefly/extract) reads alignments and called SNP sites, selects qualifying bases, and creates read-SNP observation matrices. It can emit unit-weight or quality-derived log-odds weights, plus adjacent parity links.

### 2. MSF backbone

[phirefly/msf.py](phirefly/msf.py) derives a local SNP phase backbone from read-SNP evidence.

### 3. Phaselet and hyperread compression

[phirefly/phaselet](phirefly/phaselet) builds compressed phaselets and [phirefly/hyperread](phirefly/hyperread) builds collapsed hyperread couplings. Risk-based hard bridges, optional soft bridges, and hyperread normalization control graph construction.

### 4. Ising solve and selection

[phirefly/qaia.py](phirefly/qaia.py) runs the release CFC solver. Each connected component receives multiple candidates, and Phirefly retains the sampled assignment with minimum component energy. Optional Hi-C edges are included in that joint Ising objective.

### 5. VCF export and benchmarking

[phirefly/vcf.py](phirefly/vcf.py) writes and indexes the final phase-set VCF. Truth is not used in inference. [phirefly/metrics.py](phirefly/metrics.py) calculates HE/SE and benchmark values only when a truth VCF is requested separately.

## Repository layout

```text
phirefly/                 Python package and public CLI entry points
  core/                   Alignment, I/O, matrix, spin, and runtime utilities
  extract/                BAM/VCF observation extraction
  phaselet/               Phaselet graph construction and output
  hyperread/              Hyperread coupling construction
  hic/                    Hi-C contacts, joint edges, and QC
  cli.py                  Umbrella `phirefly` command
  pipeline.py             End-to-end BAM-to-VCF workflow
  msf.py                  MSF backbone solver
  qaia.py                 CFC solver integration
  metrics.py              Benchmark and metric calculations
  vcf.py                  Phased VCF export

docs/                     Installation, parameters, Hi-C, release, and methodology notes
examples/mhc_smoke/       Small bundled truth-backed smoke example
examples/chr1/            Full chromosome 1 staged-input example
publication/              Publication benchmark tables and offline quantum replay
packaging/conda/          Personal Conda-channel recipes and build instructions
packaging/bioconda/       Unsubmitted recipe template
 tests/                   Unit, pipeline, consistency, Hi-C, and CLI tests
.github/workflows/        Cross-version unit tests and CPU smoke CI
```

## Development

Install development dependencies and run tests:

```sh
python -I -m pip install -e '.[qaia,test]'
pytest -q
```

GitHub Actions tests Python 3.10 and 3.11, builds and validates package artifacts, checks the installed wheel outside the checkout, and runs the CPU MHC smoke workflow.

CI separates ordinary tests from the MindQuantum-dependent QAIA test markers:

```sh
pytest -q -m "not qaia"
pytest -q
```

Good starting points for code contributions:

- [phirefly/pipeline.py](phirefly/pipeline.py) — public end-to-end control flow
- [phirefly/extract/bam.py](phirefly/extract/bam.py) — BAM observation extraction
- [phirefly/phaselet/build.py](phirefly/phaselet/build.py) — phaselet graph construction
- [phirefly/hic/joint.py](phirefly/hic/joint.py) — joint Hi-C solve integration
- [tests/test_pipeline.py](tests/test_pipeline.py) — end-to-end pipeline contracts

## Reproducibility and publication records

[publication](publication) contains:

- 264 BAM-to-indexed-VCF benchmark runs
- chromosome-mean quantum HE/SE records
- IBM chr22 job data
- compressed IBM Fez chr22 measured bitstrings
- an offline replay script

Replay the bundled chr22 bitstrings with NumPy:

```sh
python publication/replay_chr22.py
```

The replay calculates the original measured assignment energy and does not execute a QPU or infer HE/SE from truth.

Resource measurements and cross-platform interpretation are documented with the examples; they are reproducibility records, not strict hardware pass/fail thresholds.

## Documentation

- [Installation](docs/install.md)
- [Run parameters](docs/parameters.md)
- [Hi-C joint phasing](docs/hic.md)
- [Reproducibility and metrics](docs/reproducibility.md)
- [Release checks](docs/release.md)
- [MHC smoke example](examples/mhc_smoke/README.md)
- [Chromosome 1 example](examples/chr1/README.md)
- [Conda packaging](packaging/conda/README.md)
- [Publication records](publication/README.md)

## License

MIT License. See [LICENSE](LICENSE).
