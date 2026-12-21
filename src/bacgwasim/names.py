"""Sample names: S001, S002, ... for random trees; tip names for user trees.

SimBac numbers samples 0..N-1. BacGWASim renames them right after SimBac,
so every output (FASTA, tree, VCF, PLINK, phenotypes, pickles, plots)
uses the same names.
"""

import re

# A tip label in Newick: after '(' or ',' and before ':' (branch length)
TIP_RE = re.compile(r"([(,]\s*)([^\s(),:;]+)(\s*:)")
NAME_RE = re.compile(r"^[A-Za-z0-9_.-]+$")


def generated_names(n):
    """S001..S{n}, zero-padded to at least 3 digits."""
    width = max(3, len(str(n)))
    return ["S%0*d" % (width, i + 1) for i in range(n)]


def user_tree_names(path):
    """Read a user tree.

    Returns (names, simbac_newick): names[i] is the name of SimBac sample i,
    simbac_newick is the tree with tips renamed 0..N-1 (SimBac -t format).
    A tree whose tips are already 0..N-1 gets names S001.. like a random tree.
    Binary, rooted and ultrametric checks are done by SimBac.
    """
    try:
        with open(path) as fh:
            newick = fh.read()
    except OSError:
        raise ValueError("--user-tree: file not found: %s" % path) from None
    if ";" not in newick:
        raise ValueError("--user-tree: not a Newick tree (no ';'): %s" % path)
    newick = newick.split(";")[0].strip() + ";\n"
    labels = [m.group(2) for m in TIP_RE.finditer(newick)]
    if not labels:
        raise ValueError("--user-tree: no tip labels with branch lengths found")
    dups = sorted({x for x in labels if labels.count(x) > 1})
    if dups:
        raise ValueError(
            "--user-tree: tip names must be unique, repeated: %s" % ", ".join(dups[:5])
        )
    n = len(labels)
    if all(x.isdigit() for x in labels) and sorted(int(x) for x in labels) == list(range(n)):
        return generated_names(n), newick
    bad = [x for x in labels if not NAME_RE.match(x)]
    if bad:
        raise ValueError(
            "--user-tree: tip names may only use letters, digits, '_', '.', '-': %s"
            % ", ".join(bad[:5])
        )
    if "0" in labels:
        raise ValueError("--user-tree: '0' cannot be a tip name (PLINK reads it as missing)")
    index = {name: i for i, name in enumerate(labels)}
    simbac = TIP_RE.sub(lambda m: m.group(1) + str(index[m.group(2)]) + m.group(3), newick)
    return labels, simbac


def rename_newick(newick, names):
    """Replace SimBac tip numbers 0..N-1 by names."""
    return TIP_RE.sub(lambda m: m.group(1) + names[int(m.group(2))] + m.group(3), newick)
