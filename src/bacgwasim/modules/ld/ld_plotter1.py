"""Random subset of SNPs (at most snp_limit) for LD plotting; see bacgwasim.ld.subset_vcf."""

import numpy as np

from bacgwasim.ld import subset_vcf

subset_vcf(
    snakemake.input.vcfmaf,
    snakemake.output.subset,
    snakemake.config["snp_limit"],
    np.random.default_rng(snakemake.config["random_seed"]),
)
