# SimBac (bundled, modified)

Bacterial genome simulator used by BacGWASim. Bundled here so it can be maintained with BacGWASim.

- Upstream: https://github.com/tbrown91/SimBac (commit `0b6bcb0`)
- Authors: Thomas Brown, Xavier Didelot, Daniel J. Wilson, Nicola De Maio
- License: GPL-3.0-or-later (`GNU_GPL.txt`); original copyright headers kept
- Original usage notes: `README.upstream`

Please cite: Brown T, Didelot X, Wilson DJ, De Maio N. SimBac: simulation of whole bacterial genomes with homologous recombination. *Microbial Genomics* 2016;2(1). doi:10.1099/mgen.0.000044

## Changes from upstream

- `-t FILE`: simulate on a user-given clonal genealogy (rooted, binary, ultrametric Newick in coalescent units; tips `0..N-1`, e.g. a tree written by `-c`). N is taken from the tree. Recombination events are simulated as usual, conditioned on that tree. New file `user_tree.h`; changes in `arg.h`, `arg.cpp`, `SimBac.cpp`. Without `-t`, output is identical to upstream.

## Build

Built as `bacgwasim-simbac` (so it does not clash with the Bioconda `simbac` package):

    make install PREFIX=$CONDA_PREFIX
