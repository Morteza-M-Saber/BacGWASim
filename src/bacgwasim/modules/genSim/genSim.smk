#writing the snakemake file to simulate the genome with simbac
# -*- coding: utf-8 -*-
"""
Created on Fri june 11

@author: Masih
ای که خواهان تولدی دیگری, نخست مرگ را پذیرا باش

Simulate phylogentic tree

"""

def simbac_samples(wildcards):
    if config.get("user_tree"):
        return "-t '%s'" % config["user_tree"]
    return "-N %d" % config["num_species"]


rule genSim:
    input:
        tree = lambda wildcards: [config["user_tree"]] if config.get("user_tree") else [],
    params:
        samples = simbac_samples,
    output:
        fasta = "{output_dir}/simulations/genSim/genSim.fasta",
        phylogeny = temp("{output_dir}/simulations/genSim/genSim.nwk"),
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
