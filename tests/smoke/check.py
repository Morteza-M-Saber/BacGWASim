"""Check the outputs of a BacGWASim run against its config.

Usage: python tests/smoke/check.py <output_dir>
<output_dir> is the run's output directory (it holds configfile.yaml).
Exits 0 if every check passes, 1 otherwise.
"""

import os
import sys

import dendropy
import pandas as pd
import yaml


def count_vcf_records(path):
    with open(path) as fh:
        return sum(1 for line in fh if not line.startswith("#"))


def clade_ages(path):
    """Map each clade (frozenset of tip labels) to its age above the tips."""
    tree = dendropy.Tree.get(path=path, schema="newick", rooting="force-rooted")
    tree.calc_node_ages(is_force_max_age=True)
    return {
        frozenset(
            "0" if t.taxon.label == "zero" else t.taxon.label for t in node.leaf_iter()
        ): node.age
        for node in tree.preorder_internal_node_iter()
    }


def main(out_dir):
    with open(os.path.join(out_dir, "configfile.yaml")) as fh:
        config = yaml.safe_load(fh)
    sim = os.path.join(out_dir, "simulations")
    n_samples = config["num_species"]
    n_reps = config["phen_replication"]
    n_causal = config["num_causal_var"]
    failures = []

    def check(ok, message):
        print(("PASS " if ok else "FAIL ") + message)
        if not ok:
            failures.append(message)

    expected = [
        "genSim/genSim.fasta",
        "genSim/phylogeny.nwk",
        "genSim/sims.vcf",
        "genSim/sims_no_selection.vcf",
        "genSim/sims.pickle",
    ]
    for rep in range(n_reps):
        for name in [
            "phenSim.par",
            "phenSim.phen",
            "phenSim.pickle",
            "sims.vcf",
            "sim%d.png" % rep,
        ]:
            expected.append("phenSim/%d/%s" % (rep, name))
    if config["plot_ld"]:
        expected += ["ld/ld_plot.png", "ld/ld_stackplot.png", "ld/sims_subset.vcf"]

    for rel in expected:
        path = os.path.join(sim, rel)
        check(os.path.isfile(path) and os.path.getsize(path) > 0, "exists and not empty: " + rel)
    if failures:
        return 1

    n_var = count_vcf_records(os.path.join(sim, "genSim/sims.vcf"))
    check(n_var > 0, "sims.vcf has variants (%d)" % n_var)
    if config["num_var"] != -1:
        check(n_var == config["num_var"], "sims.vcf has num_var=%d variants" % config["num_var"])

    X = pd.read_pickle(os.path.join(sim, "genSim/sims.pickle"))
    check(
        X.shape == (n_samples, n_var),
        "sims.pickle shape %s == (%d, %d)" % (X.shape, n_samples, n_var),
    )

    for rep in range(n_reps):
        d = os.path.join(sim, "phenSim", str(rep))
        par = pd.read_csv(os.path.join(d, "phenSim.par"), sep=r"\s+")
        check(len(par) == n_causal, "rep %d: %d causal variants in .par" % (rep, len(par)))
        check(par["QTL"].isin(X.columns).all(), "rep %d: causal IDs are in sims.pickle" % rep)
        n_causal_vcf = count_vcf_records(os.path.join(d, "sims.vcf"))
        check(
            n_causal_vcf == n_causal, "rep %d: %d causal records in sims.vcf" % (rep, n_causal_vcf)
        )
        Y = pd.read_pickle(os.path.join(d, "phenSim.pickle"))
        check(len(Y) == n_samples, "rep %d: phenSim.pickle has %d samples" % (rep, len(Y)))
        check(
            list(Y.index) == list(X.index), "rep %d: phenotype samples match genotype samples" % rep
        )

    if config.get("user_tree"):
        given = clade_ages(config["user_tree"])
        got = clade_ages(os.path.join(sim, "genSim/phylogeny.nwk"))
        tol = 1e-4 * max(given.values())  # newick lengths have ~6 significant digits
        same = given.keys() == got.keys() and all(abs(given[c] - got[c]) <= tol for c in given)
        check(same, "simulated clonal tree == user tree (clades and node ages)")

    print("\n%d check(s) failed" % len(failures) if failures else "\nAll checks passed")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1]))
