from math import log

import numpy as np

# Snakemake variables
input_file = snakemake.input.causalPool_bim
output_file = snakemake.output.causal
iterationsPhen = snakemake.config["num_causal_var"]
effectSize = snakemake.config["effect_size_odr"]
# One random stream per (random_seed, replicate): replicates differ, runs repeat.
rng = np.random.default_rng(
    [snakemake.config["random_seed"], int(snakemake.wildcards.replication_index)]
)

snpList = []
variantNums = int(iterationsPhen)
effect_size_ODR = [float(item) for item in str(effectSize).split(",")]
with open(input_file, "r") as file:
    line = file.readline()
    while line:
        if "*" not in line.split()[1]:
            snpList.append(line.split()[1])
        line = file.readline()

causalNow = [str(x) for x in rng.choice(snpList, variantNums, replace=False)]
effectSizeNow = effect_size_ODR * int(variantNums / len(effect_size_ODR))
causalVar = [item for item in zip(causalNow, effectSizeNow)]
with open(output_file, "w") as txt:
    for variants in causalVar:
        txt.write("%s\t%s\n" % (variants[0], log(variants[1])))
