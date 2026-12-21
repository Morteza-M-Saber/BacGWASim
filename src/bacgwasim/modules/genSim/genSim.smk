#writing the snakemake file to simulate the genome with simbac
# -*- coding: utf-8 -*-
"""
Created on Fri june 11

@author: Masih
ای که خواهان تولدی دیگری, نخست مرگ را پذیرا باش

Simulate phylogentic tree

"""

rule genSim_names:
    """ Sample names (S001.. or user tree tip names) and SimBac-format user tree. """
    input:
        tree = lambda wildcards: [config["user_tree"]] if config.get("user_tree") else [],
    output:
        names = temp("{output_dir}/simulations/genSim/sample_names.txt"),
        tree = temp("{output_dir}/simulations/genSim/simbac_tree.nwk"),
    script:
        "sample_names.py"


def simbac_samples(wildcards, input):
    if config.get("user_tree"):
        return "-t '%s'" % input.tree
    return "-N %d" % config["num_species"]


rule genSim:
    input:
        tree = rules.genSim_names.output.tree,
    params:
        samples = simbac_samples,
    output:
        fasta = temp("{output_dir}/simulations/genSim/simbac.fasta"),
        phylogeny = temp("{output_dir}/simulations/genSim/simbac.nwk"),
    shell:
        "bacgwasim-simbac "
        "{params.samples} "
        "-B {config[genome_length]} "
        "-R {config[recomb_rate]} "
        "-r 0 "
        "-T {config[mutation_rate]} "
        "-o {output.fasta} "
        "-c {output.phylogeny} "
        "-s {config[random_seed]}"


rule genSim_rename:
    """ Rename SimBac samples 0..N-1 to the sample names. """
    input:
        fasta = rules.genSim.output.fasta,
        tree = rules.genSim.output.phylogeny,
        names = rules.genSim_names.output.names,
    output:
        fasta = "{output_dir}/simulations/genSim/genSim.fasta",
        tree = "{output_dir}/simulations/genSim/phylogeny.nwk",
    script:
        "rename_samples.py"
