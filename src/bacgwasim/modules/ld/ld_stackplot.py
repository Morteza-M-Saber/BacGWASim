"""LD-decay stacked plot, decay curve and table for the simulated SNP subset; see bacgwasim.ld."""

import numpy as np

from bacgwasim.ld import (
    genome_length_from_vcf,
    plot_ld_decay,
    plot_ld_decay_curve,
    read_vcf_table,
    snp_pairs,
    write_decay_table,
)

vcf = snakemake.input.vcf_subset
pos = read_vcf_table(vcf, usecols=["POS"])["POS"].to_numpy()
genome_length = genome_length_from_vcf(vcf) or int(pos.max())
dist, r2 = snp_pairs(np.genfromtxt(snakemake.input.ld), pos)
plot_ld_decay(dist, r2, genome_length, snakemake.output.ld_stackplot)
plot_ld_decay_curve(dist, r2, genome_length, snakemake.output.curve)
write_decay_table(dist, r2, genome_length, snakemake.output.table)
