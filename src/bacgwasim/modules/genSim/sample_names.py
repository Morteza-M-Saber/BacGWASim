"""Write sample names (one per SimBac sample) and the SimBac-format user tree."""

from bacgwasim.names import generated_names, user_tree_names

if snakemake.config.get("user_tree"):
    names, simbac_tree = user_tree_names(snakemake.config["user_tree"])
else:
    names, simbac_tree = generated_names(snakemake.config["num_species"]), ""

with open(snakemake.output.names, "w") as fh:
    fh.write("\n".join(names) + "\n")
with open(snakemake.output.tree, "w") as fh:
    fh.write(simbac_tree)
