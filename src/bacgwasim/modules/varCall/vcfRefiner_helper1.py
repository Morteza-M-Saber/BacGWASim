"""Keep num_var randomly chosen variants (or all of them when num_var is -1)."""

import sys
from shutil import copyfile

import numpy as np

vcf_input = snakemake.input.vcf
vcf_output = snakemake.output.vcf
varNumber = snakemake.config["num_var"]

if varNumber == -1:
    copyfile(vcf_input, vcf_output)
else:
    with open(vcf_input) as fh:
        lines = fh.readlines()
    info_lines = [line for line in lines if line.startswith("#")]
    var_lines = [line for line in lines if not line.startswith("#")]

    if varNumber > len(var_lines):
        sys.exit(
            "num_var=%d requested, but only %d variants passed the MAF filter. "
            "Lower --num-var, or raise --mutation-rate or --genome-length."
            % (varNumber, len(var_lines))
        )

    rng = np.random.default_rng(snakemake.config["random_seed"])
    rand_indx = np.sort(rng.choice(len(var_lines), varNumber, replace=False))
    with open(vcf_output, "w") as txt:
        txt.writelines(info_lines)
        for var_choice in rand_indx:
            txt.write(var_lines[var_choice])
