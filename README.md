[![Bioconda version](https://img.shields.io/conda/vn/bioconda/bacgwasim.svg?label=Bioconda)](https://anaconda.org/bioconda/bacgwasim)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/bacgwasim.svg?label=Downloads)](https://bioconda.github.io/recipes/bacgwasim/README.html)

# BacGWASim

**Simulate bacterial populations with realistic genomes and phenotypes, and measure linkage disequilibrium in your own data.**

BacGWASim generates whole-genome variants, phylogenies and phenotypes of bacterial populations with known causal variants, the ground truth needed to test and benchmark bacterial GWAS and machine-learning methods. It models what makes bacteria hard to analyse: strong genome-wide linkage disequilibrium (LD), recombination and population structure.

<img src="docs/images/example1_quantitative.png" width="420" alt="Simulated phylogeny with phenotypes and causal variants"> <img src="docs/images/ld_decay_curve_spn.png" width="420" alt="LD decay in Streptococcus pneumoniae">

## Features

- **Genomes and phylogenies**: any number of samples, genome length, mutation and recombination rates; random trees or [your own tree with your own sample names](#using-your-own-tree)
- **Phenotypes with known causal variants**: quantitative or case-control, chosen number of causal variants, effect sizes, heritability and prevalence, many replicates per population
- **Ready for analysis**: VCF, FASTA alignment, Newick tree, GCTA phenotype files and pandas pickles for GWAS tools and machine learning ([outputs](#outputs))
- **LD and LD-decay plots for simulations and for real populations**: `BacGWASim ld --vcf your.vcf.gz` plots LD of your isolates and writes a table to compare with simulations ([LD and LD-decay plots](#ld-and-ld-decay-plots))
- **Reproducible**: one random seed fixes the whole run
- **Easy to install**: one conda command from [Bioconda](https://bioconda.github.io/recipes/bacgwasim/README.html), Linux and macOS

## Quick start

```bash
conda create -n BacGWASim bacgwasim -c conda-forge -c bioconda
conda activate BacGWASim

BacGWASim --num-species 100 --cores 4                         # simulate 100 genomes and phenotypes
BacGWASim ld --vcf my_isolates.vcf.gz --output-dir ld_results  # LD plots for your own data
```

Results are written to `results_BacGWASim/simulations/` ([outputs](#outputs)); `BacGWASim --help` and `BacGWASim ld --help` list all options.

## Contents

[What's new](#whats-new-in-v32) · [Installation](#installation) · [Usage](#usage) · [Simulation parameters](#simulation-parameters) · [Using your own tree](#using-your-own-tree) · [Outputs](#outputs) · [Examples](#examples) · [LD and LD-decay plots](#ld-and-ld-decay-plots) · [Citation](#citations) · [License](#license)

## What's new in v3.2

- `BacGWASim ld`: LD and LD-decay plots for your own VCF (real populations), the same plots as for simulations (see [LD and LD-decay plots](#ld-and-ld-decay-plots))
- New LD outputs: `ld_decay_curve.png` (mean r² against distance) and `ld_decay.csv` (per-distance table for comparing populations and simulations)

## What's new in v3.1

- Simulate on your own phylogenetic tree, with your own sample names: `user_tree` / `--user-tree` (see [Using your own tree](#using-your-own-tree))
- Consistent sample names in all outputs: `S001`, `S002`, ... (or your tree's names)
- Works with current tools (Python 3.11+, Snakemake 8/9, NumPy 2, pandas 3); SimBac is bundled, no separate `simbac` package
- `random_seed` makes the whole run reproducible (genomes, causal variants, phenotypes, plots)
- LD decay plot with r² classes 0–0.2 / 0.2–0.4 / 0.4–0.6 / 0.6–1 and clearer layout (see [LD and LD-decay plots](#ld-and-ld-decay-plots))
- Bug fixes, clearer config errors, failed runs exit non-zero
- License: GPL-3.0-or-later (was MIT)

## Motivation

Identification of genomic elements underlying bacterial phenotypes such as resistance to antibiotics, virulence and fermentation is a fundamental step for a better understanding of the molecular mechanisms of these traits, and may be able to inform new clinical, industrial and agricultural interventions.

BacGWASim is designed to simulate whole-genomes and phenotypes of large bacterial populations focusing on unique characteristics of bacteria such as strong genome-wide linkage disequilibrium and population stratification. The data produced by BacGWASim provides a means to 1) evaluate the power and limitations of existing bacterial Machine learning and genome-wide association study methods and 2) develop and benchmark novel tools for bacterial genotype-to-phenotype mapping.

## Citations

Original BacGWASim implementation paper: `Saber, Morteza M., Shapiro, B Jesse` [Benchmarking bacterial genome-wide association study methods using simulated genomes and phenotypes.](https://www.microbiologyresearch.org/content/journal/mgen/10.1099/mgen.0.000337#tab2) `Microbial Genomics https://doi.org/10.1099/mgen.0.000337`

## Installation

BacGWASim is available on Bioconda: [bioconda.github.io/recipes/bacgwasim](https://bioconda.github.io/recipes/bacgwasim/README.html) (package files: [anaconda.org/bioconda/bacgwasim](https://anaconda.org/bioconda/bacgwasim)).

With conda (recommended; `mamba` is faster):

```bash
conda create -n BacGWASim bacgwasim -c conda-forge -c bioconda
conda activate BacGWASim
```

From the repository (dependencies and tested versions are in [environment.yml](environment.yml)):

```bash
git clone https://github.com/Morteza-M-Saber/BacGWASim
cd BacGWASim
conda env create -f environment.yml
conda activate BacGWASim
make -C third_party/simbac install PREFIX=$CONDA_PREFIX   # builds the bundled SimBac
pip install .
```

On Linux with an older glibc (< 2.34), add `sysroot_linux-64=2.28` to the environment before running `make`.

## Usage

```bash
BacGWASim --cores 4                            # default parameters
BacGWASim --config my_config.yaml --cores 4    # your parameters
BacGWASim --help                               # all options
BacGWASim ld --vcf my.vcf.gz --output-dir ld   # LD plots for your own data
```

Start `my_config.yaml` from the [default config](src/bacgwasim/configfile.yaml); any option can also be given on the command line (it overrides the config). If the filesystem is slow, increase `--latency-wait`.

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
case: 50                              # Use when phen_type='cc', case + control must not be bigger than num_species, each at least 10
control: 50                           # Use when phen_type='cc', case + control must not be bigger than num_species, each at least 10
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
- tip names unique, using letters, digits, `_`, `.` or `-` (e.g. isolate IDs); they become the sample names in all outputs

Example (4 samples): `((isolate_A:0.3,isolate_B:0.3):0.9,(isolate_C:0.5,isolate_D:0.5):0.7);`

A tree from a previous run (`simulations/genSim/phylogeny.nwk`) can be reused as is. Trees with tips `0`, `1`, ..., `N-1` (as written by SimBac) also work; their samples are named `S001`, `S002`, ...

## Outputs

BacGWASim produces the following outputs in `<output_dir>/simulations/`. Samples are named `S001`, `S002`, ... (or by the user tree's tip names) in every file.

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
  ld_stackplot.png       # LD decay: r2 classes by SNP distance
  ld_decay_curve.png     # LD decay: mean r2 of SNP pairs by distance
  ld_decay.csv           # LD decay table per distance bin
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

## Examples

Each plot shows the simulated phylogeny; the circle at each tip is the sample's phenotype (color scale at the bottom left), and the bar shows which causal variants the sample carries (red: present, blue: absent), one slot per causal variant.

1. **Quantitative phenotype** (default): 40 samples, 8 causal variants, heritability 1.
   `BacGWASim --num-species 40 --num-causal-var 8`
   ![Example 1](docs/images/example1_quantitative.png)

2. **Case-control phenotype**: 100 samples (50 cases, 50 controls), 16 causal variants.
   `BacGWASim --num-species 100 --phen-type cc --case 50 --control 50 --num-causal-var 16`
   ![Example 2](docs/images/example2_case_control.png)

3. **Lower heritability**: 100 samples, 8 causal variants, heritability 0.5, so the phenotype follows the causal variants only in part.
   `BacGWASim --num-species 100 --num-causal-var 8 --heritability 0.5`
   ![Example 3](docs/images/example3_heritability.png)

4. **Large population**: 500 samples, 10 causal variants with odds ratios 2 to 6.
   `BacGWASim --num-species 500 --num-causal-var 10 --effect-size-odr 2,3,4,5,6`
   ![Example 4](docs/images/example4_large.png)

5. **Your own tree and sample names**: 13 isolates in five sequence types, 4 causal variants.
   `BacGWASim --user-tree isolates.nwk --num-causal-var 4 --effect-size-odr 2,4`, where `isolates.nwk` is:
   ```
   (((ST131_1:0.1,ST131_2:0.1):0.2,(ST131_3:0.15,ST131_4:0.15):0.15):1.2,(((ST73_1:0.2,ST73_2:0.2):0.3,ST73_3:0.5):0.6,((ST95_1:0.25,ST95_2:0.25):0.45,((ST69_1:0.1,ST69_2:0.1):0.3,(ST10_1:0.2,ST10_2:0.2):0.2):0.3):0.4):0.4);
   ```
   ![Example 5](docs/images/example5_user_tree.png)

All other parameters are the defaults (see [Simulation parameters](#simulation-parameters)); each command reproduces its plot (`simulations/phenSim/0/sim0.png`).

# LD and LD-decay plots

In bacteria, linkage disequilibrium (LD) between two SNPs falls with the distance between them, mainly within the length of a recombination import, and then levels off at a baseline set by the clonal population structure. How fast LD decays depends on the recombination rate. BacGWASim draws the same LD plots for every simulation (`simulations/ld/`) and, with `BacGWASim ld`, for your own data:

- `ld_plot.png`: r² between SNP pairs along the genome (the bar on top marks SNP positions).
- `ld_stackplot.png`: for each distance bin, the proportion of SNP distances whose mean r² falls in each r² class (0–0.2, 0.2–0.4, 0.4–0.6, 0.6–1) (Due to the circular nature of the genome, at distances >10 kb the two SNPs could in fact be closer to each other, leading to a minor increase of LD for a portion of pairs).
- `ld_decay_curve.png`: mean r² of SNP pairs against the distance between them (log scale), the usual LD-decay curve.
- `ld_decay.csv`: one row per distance bin of the stacked plot: number of SNP pairs, mean r² of SNP pairs, and the share of each r² class.

## Your own data

```bash
BacGWASim ld --vcf my_population.vcf.gz --output-dir ld_results
```

The VCF holds haploid SNP calls of your isolates against one reference genome (plain or bgzipped, e.g. from snippy-core or snp-sites). BacGWASim keeps biallelic SNPs with minor allele frequency ≥ `--ld-maf`, samples `--snp-limit` of them at random, computes r² between all sampled pairs with plink and draws the plots.

| Option | Default | Description |
|---|---|---|
| `--vcf FILE` | required | VCF of haploid SNP calls (`.vcf` or `.vcf.gz`) |
| `--output-dir DIR` | required | Folder for the plots and table |
| `--ld-maf FLOAT` | 0.1 | Minimum minor allele frequency, in ]0, 0.5]; lower values give noisier r² |
| `--snp-limit INT` | 1000 | Number of SNPs sampled for LD |
| `--random-seed INT` | 1487 | Seed for the SNP sample |
| `--contig NAME` | contig with most SNPs | Contig (chromosome) to use |
| `--genome-length INT` | from the VCF header | Genome length (bp); else the last SNP position |
| `--threads INT` | 1 | Threads for plink |

With 1000 SNPs a run takes under a minute (0.5 GB memory). `ld_plot.png` draws one cell per SNP pair, so time and memory grow with the square of `--snp-limit` (2000 SNPs: about 2 minutes, 1.4 GB; 5000 SNPs: about 11 minutes, 8 GB). The stacked plot uses the mean r² of each distance and so changes with `--snp-limit`; the curve and the `mean_r2_pairs` column of `ld_decay.csv` do not, so use those to compare populations.

**Example: *Streptococcus pneumoniae*.** 603 genomes from Massachusetts (SNPs against the Spn23F reference, about 2.2 Mb; data from the [pyseer tutorial](https://doi.org/10.6084/m9.figshare.7588832)):

```bash
BacGWASim ld --vcf snps.vcf.gz --output-dir ld_pneumo --threads 4
```

<img src="docs/images/ld_plot_spn.jpg" width="640" alt="LD plot, S. pneumoniae">

<img src="docs/images/ld_stackplot_spn.png" width="640" alt="LD decay stacked plot, S. pneumoniae">

<img src="docs/images/ld_decay_curve_spn.png" width="640" alt="LD decay curve, S. pneumoniae">

LD is strong between SNPs less than about 1 kb apart and decays to a low baseline (mean r² about 0.05) by about 10 kb, the pattern of a frequently recombining species.

## Simulations

Every simulation makes the LD plots in `<output_dir>/simulations/ld/`. The three runs below differ only in the recombination rate (200 samples, all other parameters default) and reproduce the plots shown here:

```bash
BacGWASim --num-species 200 --recomb-rate 0.0001 --output-dir ld_recomb0.0001 --cores 4
BacGWASim --num-species 200 --recomb-rate 0.001  --output-dir ld_recomb0.001  --cores 4
BacGWASim --num-species 200 --recomb-rate 0.01   --output-dir ld_recomb0.01   --cores 4
```

LD plotting options (command line or config file):

| Option | Config key | Default | Description |
|---|---|---|---|
| `--plot-ld BOOL` | `plot_ld` | True | Make the LD plots |
| `--snp-limit INT` | `snp_limit` | 1000 | Number of SNPs sampled for LD (time and memory grow with its square) |
| `--ld-maf FLOAT` | `ld_maf` | 0.1 | Minimum minor allele frequency of the SNPs used for LD |
| `--random-seed INT` | `random_seed` | 1487 | Seed of the whole run, including the SNP sample |

For example, more SNPs and a lower frequency cut-off:

```bash
BacGWASim --num-species 200 --recomb-rate 0.001 --snp-limit 2000 --ld-maf 0.05 --output-dir ld_dense
```

To re-plot a finished simulation with other settings without simulating again, give its VCF to `BacGWASim ld`:

```bash
BacGWASim ld --vcf ld_recomb0.01/simulations/genSim/sims_no_selection.vcf --output-dir ld_recomb0.01_replot --snp-limit 500 --ld-maf 0.05
```

**Low recombination (rate 0.0001)**

<img src="docs/images/ld_plot_recomb0.0001.jpg" width="640" alt="LD plot, recombination rate 0.0001">

<img src="docs/images/ld_stackplot_recomb0.0001.png" width="640" alt="LD decay stacked plot, recombination rate 0.0001">

<img src="docs/images/ld_decay_curve_recomb0.0001.png" width="640" alt="LD decay curve, recombination rate 0.0001">

**Moderate recombination (rate 0.001)**

<img src="docs/images/ld_plot_recomb0.001.jpg" width="640" alt="LD plot, recombination rate 0.001">

<img src="docs/images/ld_stackplot_recomb0.001.png" width="640" alt="LD decay stacked plot, recombination rate 0.001">

<img src="docs/images/ld_decay_curve_recomb0.001.png" width="640" alt="LD decay curve, recombination rate 0.001">

**High recombination (rate 0.01, default)**

<img src="docs/images/ld_plot_recomb0.01.jpg" width="640" alt="LD plot, recombination rate 0.01">

<img src="docs/images/ld_stackplot_recomb0.01.png" width="640" alt="LD decay stacked plot, recombination rate 0.01">

<img src="docs/images/ld_decay_curve_recomb0.01.png" width="640" alt="LD decay curve, recombination rate 0.01">

With little recombination LD stays high across the whole genome; as the recombination rate increases, LD drops and is confined to SNPs only a few hundred base pairs apart.

## Matching a simulation to your population

To simulate a population with LD like yours, run `BacGWASim ld` on your data, simulate with a few values of `--recomb-rate` (and, if needed, `--mutation-rate`), and pick the run whose `mean_r2_pairs` in `ld_decay.csv` (or decay curve) is closest to yours, both at short distances and at the baseline:

```python
import pandas as pd

real = pd.read_csv("ld_results/ld_decay.csv")
sim = pd.read_csv("results_BacGWASim/simulations/ld/ld_decay.csv")
both = real.merge(sim, on="distance_bin_kb", suffixes=("_real", "_sim"))
print(both[["distance_bin_kb", "mean_r2_pairs_real", "mean_r2_pairs_sim"]])
```

# Verification

With implemented evolutionary models and parameters for simulation of phylogenetic tree, genome content and phenotype, BacGWASim seeks to accurately simulate the important characteristics of bacterial genomes and populations. The main feature that distinguishes bacterial populations from eukaryotes is genome-wide linkage disequilibrium (LD).

Genome-wide Linkage disequilibrium is one of the main features of bacterial population due to their clonal expansion. However, the genome-wide LD can be disrupted by homologous recombination which occur in bacteria in various degrees depending on the species. LD plots show that BacGWASim correctly captures the genome-wide LD while no recombination is simulated with decreasing LD levels in proportion with rate of homologous recombination simulated

![alt text](docs/images/LDRangeComparison.png)

The distribution of linkage, measured as r2 scores binned into three categories, is shown as a function of distance in the genome, in units of kilobase pairs, within genomes of simulated (left panels) and real (right panels) bacteria.

# License

BacGWASim is licensed under the GNU General Public License v3.0 or later (see [LICENSE](LICENSE)). Releases up to v2.2.0 were MIT-licensed.
