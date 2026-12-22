"""LD map for the simulated SNP subset; see bacgwasim.ld.plot_ld_map."""

import numpy as np

from bacgwasim.ld import plot_ld_map, read_vcf_table

positions = read_vcf_table(snakemake.input.vcf_subset)["POS"].values.tolist()
plot_ld_map(
    np.genfromtxt(snakemake.input.ld),
    positions,
    snakemake.config["genome_length"],
    snakemake.output.plot,
)
