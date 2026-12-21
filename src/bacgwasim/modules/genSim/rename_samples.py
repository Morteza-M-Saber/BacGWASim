"""Rename SimBac samples 0..N-1 in the FASTA and clonal tree."""

from bacgwasim.names import rename_newick

with open(snakemake.input.names) as fh:
    names = fh.read().split()

with open(snakemake.input.fasta) as src, open(snakemake.output.fasta, "w") as out:
    for line in src:
        out.write(">%s\n" % names[int(line[1:])] if line.startswith(">") else line)

with open(snakemake.input.tree) as src, open(snakemake.output.tree, "w") as out:
    out.write(rename_newick(src.read().strip(), names) + "\n")
