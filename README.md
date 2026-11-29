<h2><img src="docs/assets/phirefly-logo.png" alt="" width="56" align="absmiddle"> Phirefly</h2>

Phirefly phases heterozygous SNPs from aligned long reads and writes a phased VCF.
It groups SNPs whose relative phase is well supported, then uses reads that span the groups to determine their orientations. Hi-C contacts are optional.

### Install

For the current release on Linux x86-64:

```sh
conda create -n phirefly --override-channels -c conda-forge -c bioconda python=3.11 pip htslib -y
conda activate phirefly
python -m pip install 'phirefly[qaia,benchmark] @ https://github.com/wangyf1125/Phirefly/archive/refs/tags/v0.2.3.tar.gz'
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

Wang Y, Le MK and Li H. [Phirefly: hierarchical quantum haplotype phasing at the chromosome scale](https://www.biorxiv.org/content/10.64898/2026.11.24.768929v2). bioRxiv, 2026.

The command-line tool uses a classical sampler. In the paper, we also ran the compressed graphs from all 22 HG002 autosomes on quantum hardware, one component at a time. [Benchmark data and IBM replay](publication/README.md).

<a href="docs/assets/figure-1.pdf"><img src="docs/assets/figure-1.png" width="520" alt="Figure 1. Reads support local SNP groups; reads spanning groups determine their relative orientations and the final haplotypes."></a>

Figure 1 from Wang et al. ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). [Open the vector PDF](docs/assets/figure-1.pdf).
