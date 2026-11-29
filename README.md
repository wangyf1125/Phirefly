<p align="center">
  <img src="docs/assets/phirefly-logo.png" alt="Phirefly" width="300">
</p>
<p align="center">
  <a href="https://github.com/wangyf1125/Phirefly/tags"><img src="https://img.shields.io/github/v/tag/wangyf1125/Phirefly?sort=semver&amp;label=GitHub" alt="Latest GitHub tag"></a>
  <a href="https://doi.org/10.64898/2026.11.24.768929"><img src="https://img.shields.io/static/v1?label=paper%20DOI&amp;message=10.64898%2F2026.11.24.768929&amp;color=007c83" alt="Paper DOI: 10.64898/2026.11.24.768929"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue" alt="Software license: MIT"></a>
</p>

Phirefly phases heterozygous SNPs from aligned long reads and writes a phased VCF.
On a CPU, it first phases small groups of SNPs with consistent read support.
The remaining problem is to orient these groups using reads that span them.
We ran this step on D-Wave and IBM quantum hardware. The command-line tool uses a classical solver on a CPU or GPU.

### Install

Install Phirefly 0.2.3 on Linux x86-64 from the [`y1fei` Conda channel](https://anaconda.org/y1fei/phirefly):

```sh
conda create -n phirefly --override-channels -c y1fei -c conda-forge -c bioconda python=3.11 y1fei::phirefly=0.2.3 -y
conda activate phirefly
phirefly --version
```

### Run

Use a coordinate-sorted, indexed BAM and an indexed VCF of unphased heterozygous SNPs on the same reference.

```sh
phirefly run --bam reads.bam --vcf sites.vcf.gz --sample HG002 \
    --region chr22:1-50818468 --out-dir out/chr22
```

The command prints the path to the indexed phased VCF. It runs on CPU by default.
Add `--hic-bam hic.bam` to use Hi-C, or `--backend gpu-float32` with a [GPU installation](docs/install.md#gpu).

[Try the small HG002 example](examples/mhc_smoke) | [Chromosome 1 example](examples/chr1) | [Parameters](docs/parameters.md)

### Method

In the paper, we built compressed graphs from all 22 HG002 autosomes and ran each connected component containing edges as a separate quantum problem. [Benchmark data and IBM replay](publication/README.md).

<a href="docs/assets/figure-1.pdf"><img src="docs/assets/figure-1.png" width="520" alt="Figure 1. Reads support local SNP groups; reads spanning groups determine their relative orientations and the final haplotypes."></a>

Figure 1 from Wang et al. ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). [Open the original vector PDF](docs/assets/figure-1.pdf).

### Citation

Yifei Wang, Megan K. Le and Heng Li. [Phirefly: hierarchical quantum haplotype phasing at the chromosome scale](https://www.biorxiv.org/content/10.64898/2026.11.24.768929v2). bioRxiv, 2026. [doi:10.64898/2026.11.24.768929](https://doi.org/10.64898/2026.11.24.768929).
