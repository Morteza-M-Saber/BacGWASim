[![Anaconda-Server Badge](https://anaconda.org/bioconda/bacgwasim/badges/installer/conda.svg)](https://conda.anaconda.org/bioconda)
[![Bioconda](https://img.shields.io/conda/dn/bioconda/bacgwasim.svg?label=Bioconda)](https://bioconda.github.io/recipes/bacgwasim/README.html)

# BacGWASim

A simulator for Bacterial Machine learning and Genome-wide Association studies (BacGWASim v3.0.0)

---

## What's new in v3.0

- Simulate on your own phylogenetic tree: `user_tree` / `--user-tree` (see [Using your own tree](#using-your-own-tree))
- SimBac is now bundled ([third_party/simbac](third_party/simbac)) and built with BacGWASim; the separate `simbac` package is no longer needed
- License changed from MIT to GPL-3.0-or-later (required by bundled SimBac)
- Results identical to v2.2 for the same config and seed

## What's new in v2.2

- Works with current tools: Python 3.11+, Snakemake 8/9, pandas 3, NumPy 2 (`pyvcf` no longer needed)
- `random_seed` now makes the whole run reproducible (genomes, causal variants, phenotypes, plots)
- Fixes: non-integer odds ratios, `num_var` errors, case/control counts, clear config errors, failed runs exit non-zero
- Modern packaging (`pip install .`), `bacgwasim` command alias, smoke test
- Genomes identical to v2.1.1 for the same seed; phenotypes differ (v2.1.1 did not seed them)

## Motivation

Identification of genomic elements underlying bacterial phenotypes such as resistance to antibiotics, virulence and fermentation is a fundamental step for a better understanding of the molecular mechanisms of these traits, and may be able to inform new clinical, industrial and agricultural interventions.

BacGWASim is designed to simulate whole-genomes and phenotypes of large bacterial populations focusing on unique characteristics of bacteria such as strong genome-wide linkage disequilibrium and population stratification. The data produced by BacGWASim provides a mean to 1) evaluate the power and limitations of existing bacterial Machine learning and Genome-Wide assoctation study methods and 2) develop and benchmark novel tools for bacterial genotype to phenotype mapping tools.

## Citations

Original BacGWASim implementation paper: `Saber, Morteza M., Shapiro, B Jesse` [Benchmarking bacterial genome-wide association study methods using simulated genomes and phenotypes.](https://www.microbiologyresearch.org/content/journal/mgen/10.1099/mgen.0.000337#tab2) `Microbial Genomics https://doi.org/10.1099/mgen.0.000337`

Genomes are simulated with a bundled, modified copy of SimBac ([third_party/simbac](third_party/simbac)): `Brown T, Didelot X, Wilson DJ, De Maio N` SimBac: simulation of whole bacterial genomes with homologous recombination. `Microbial Genomics https://doi.org/10.1099/mgen.0.000044`

## Requirements

Between parenthesis the versions the script was tested against:

- `python` 3.11+ (3.15)
- `numpy` (2.5)
- `scipy` (1.18)
- `pandas` (3.1)
- `matplotlib` 3.7+ (3.11)
- `DendroPy` (5.1.3)
- `PyYAML` (6.0)
- `snakemake` 8+ (9.27)
- `bcftools` 1.11+ (1.25)
- `plink` (1.9)
- `GCTA` (1.94.1)
- `snp-sites` (2.5.1)
- C++ compiler, `make` and `GSL` (2.6), to build the bundled [SimBac](third_party/simbac)

## Installation - Using conda
BacGWASim is currently available on Bioconda. To install, run the following command. It is recommended to use `mamba` instead of `conda` for a quicker installation.
```bash
conda create -n BacGWASim bacgwasim -c conda-forge -c bioconda
conda activate BacGWASim
```

## Installation - Using the repository

BacGWASim is build based on Snakemake and can be installed locally as following:

1.  Clone workflow into working directory

```
git clone https://github.com/Morteza-M-Saber/BacGWASim
cd BacGWASim
```

2. Install dependencies:
   The easiest way to install BacGWASim dependencies is through [`mamba`](https://github.com/mamba-org/mamba) (a modern alternative to `conda`). **It is recommended to install dependencies inside an isolated environment to avoid package conflicts**:

```bash
mamba env create --file requirements.yaml
```

3. Build the bundled SimBac and install the python package.

```bash
make -C third_party/simbac install PREFIX=$CONDA_PREFIX
pip install .
```

On Linux with an older glibc (< 2.34), add `sysroot_linux-64=2.28` to the environment before running `make`.

4. Copy the default config and edit it, or pass arguments on the command line (`BacGWASim --help`).

```
cp src/bacgwasim/configfile.yaml my_config.yaml
```

5. Execute workflow, determine number of available cpu cores for parallelization

```
BacGWASim --config my_config.yaml --cores 5
```

In case the filesystem suffer from latency, consider increasing the `--latency-wait` accordingly.

## Simulation parameters

All the simulation parameters are included in `configfile.yaml` (defaults shown) and can be adjusted:

```
# Output directory name
output_dir: results_BacGWASim  # Path to the output directory

# Genome simulation parameters
num_species: 200      # Number of samples in the simulated population (ignored if user_tree is set)
user_tree: null       # Optional Newick tree to simulate on, see README 'Using your own tree' (sets num_species)
genome_length: 20000  # Length of the genome (.bp)
mutation_rate: 0.06   # Mutation rate
recomb_rate: 0.01     # Recombination rate
maf: 0.01             # Minor allele frequency threshold of rare alleles to be discarded
num_var: -1           # Number of simulated variants, if kept '-1', variant number will be solely a function of mutation rate
random_seed: 1487     # Random seed; same seed + config = identical results

# Phenotype simulation parameters
phen_type: quant                      # Type of simulated phenotype,'cc':binary case-control, 'quant': quantitative
num_causal_var: 16                    # Number of causal markers
causal_maf_min: 0.1                   # Minimum MinorAlleleFrequency of causal markers
causal_maf_max: 0.4                   # Maximum MinorAlleleFrequency of causal markers
causal_ld_max: 0.6                    # Maximum permitted r2 score between pairs of causal markers in window size of 1000 candidate causal markers meeting causal_maf_min and causal_maf_max thresholds
effect_size_odr: 2,3,4,7,10,11,15,20  # Effect sizes of causal markers (.odds ratios) (comma separated; num_causal_var must be a multiple of their count)
phen_replication: 10                  # Number of phenotype replication sets
heritability: 1                       # Heritability of phenotype
disease_prevalence: 0.5               # Prevalence of phenotype
case: 50                              # Use when phen_type='cc', case + control must not be bigger than num_species
control: 50                           # Use when phen_type='cc', case + control must not be bigger than num_species
simvis_dpi: 100                       # Set the DPI for the simVis plot

# Linkage Disequilibrium plotting
plot_ld: True    # Generate the LD plot
snp_limit: 1000  # Number of SNPs randomly selected for plotting linkage map (Increasing this number will significatnly increase computation time)
ld_maf: 0.1      # Minimum MinorAlleleFrequency of markers for LD plotting (Lower this value, it is more difficult to estimate accurate r2 values between pairs of markers leading to more noisy plot)

# Runtime parameters
cores: 1         # Number of cores available for computations
latency_wait: 3  # Time to wait (in sec) after a job to ensure all files are present
```

## Using your own tree

By default the clonal genealogy is random. To simulate on your own tree instead, set `user_tree: my_tree.nwk` in the config (or `--user-tree my_tree.nwk`). Recombination and mutations are then simulated on that tree as SimBac would, and `num_species` is taken from the tree.

The tree must be:

- Newick, one tree, rooted and strictly binary
- ultrametric (all tips at the same distance from the root)
- branch lengths in coalescent units (as SimBac uses; SimBac trees are on average about 2 units tall)
- tips labelled `0`, `1`, ..., `N-1`, each once

Example (4 samples): `((0:0.3,1:0.3):0.9,(2:0.5,3:0.5):0.7);`

A tree from a previous run (`simulations/genSim/phylogeny.nwk`, with `zero` renamed back to `0`) can be reused as is.

## Outputs

BacGWASim produces the following outputs in `<output_dir>/simulations/`:

```
genSim/
  sims.vcf               # Multi-sample variant call file excluding rare alleles in vcf format (used for phenotype simulation)
  sims.pickle            # Multi-sample variant call file excluding rare alleles in pandas pickle format (for machine learning analysis)
  sims_no_selection.vcf  # Multi-sample variant call file including rare alleles
  genSim.fasta           # Multiple-sequence alignment of simulated genomes in fasta format
  phylogeny.nwk          # phylogenetic tree of the simulated population in newick format

phenSim/<i>/               # one folder per phenotype replicate
  phenSim.log            # GCTA log file
  phenSim.par            # ID, MAF and effect size of causal variants
  phenSim.phen           # Simulated phenotypes
  phenSim.pickle         # Simulated phenotypes in pandas pickle format
  sim<i>.png             # Distribution of phenotypes and causal variants in the population
  sims.vcf               # Causal variants inclusion across samples

ld/
  ld_plot.png            # Genome-wide linkage disequilibrium (LD) plot
  ld_stackplot.png       # Plot illustrating the relationship between R2 and distance of SNPs
  sims_subset.vcf        # Subset of the sims_no_selection.vcf file used for the plots

```

## Usage for Machine-learning models

BacGWASim outputs the simulated genotype matrix and phenotypes in pickle format that could be used to train machine-learning models as below:

```
import pandas as pd
X = pd.read_pickle("genSim/sims.pickle")
Y = pd.read_pickle("phenSim/0/phenSim.pickle")
```

## Usage for GWAS tools

BacGWASim also outputs the simulated genotype in vcf format and phenotypes in gcta-compliant format that could be used by various GWAS tools.

## Testing

Run a quick end-to-end check (about 30 s; needs the tools above on `PATH`):

```bash
tests/smoke/run.sh /tmp/bacgwasim_smoke
```

Contributors: run `pre-commit install` once to get the style checks on every commit.

## Examples

BacGWASim graphs the simulated genotype-phenotypes as color-coded phylogenetic tree and causal variants presence-absence as heat-map.

1. Simulation of a population of size 40 with 50 segregating sites as causal variants.
   ![alt text](docs/images/mytree40_50.png)

2. Simulation of a population of size 100 with 50 segregating sites as causal variants.
   ![alt text](docs/images/mytree100_50.png)

3. Simulation of a population of size 500 with 10 segregating sites as causal variants.
   ![alt text](docs/images/mytree500_10.png)

# Verification

With implemented evolutionary models and parameters for simulation of phylogenetic tree, genome content and phenotype, BacGWASim seeks to accurately simulate the important characteristics of bacterial genomes and populations. The main feature that distinguishes bacterial populations from eukaryotes is genome-wide linkage disequilibrium (LD).

Genome-wide Linkage disequilibrium is one of the main features of bacterial population due to their clonal expansion. However, the genome-wide LD can be disrupted by homologous recombination which occur in bacteria in various degrees depending on the species. LD plots show that BacGWASim correctly captures the genome-wide LD while no recombination is simulated with decreasing LD levels in proportion with rate of homologous recombination simulated

![alt text](docs/images/LDRangeComparison.png)

The distribution of linkage, measured as r2 scores binned into three categories, is shown as a function of distance in the genome, in units of kilobase pairs, within genomes of simulated (left panels) and real (right panels) bacteria.

# License

BacGWASim is licensed under the GNU General Public License v3.0 or later (see [LICENSE](LICENSE)). Releases up to v2.2.0 were MIT-licensed.
