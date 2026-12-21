"""
ای که خواهان تولدی دیگری, نخست مرگ را پذیرا باش
"""

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.clf()
plt.rc("font", family="serif")
matplotlib.use("Agg")


def format_kb(num):
    if num >= 1000 or num == 0:
        return str(int(num / 1000))
    else:
        return str(num / 1000)


R2_CLASSES = [0, 0.2, 0.4, 0.6, 1]  # r2 classes as in the BacGWASim paper, plus 0-0.2
DIST_EDGES = [0, 50, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000]
DIST_EDGES += [10**6 * k for k in (1, 2, 5, 10, 20)]


def distance_edges(max_dist):
    """Bin edges up to max_dist; the last bin is open-ended (>= its lower edge)."""
    edges = [e for e in DIST_EDGES if e < max_dist]
    return edges + [max_dist]


def LDstackplot(dist, r2, max_dist, out, figsize, colors):
    """Stacked bars: for each distance bin, the share of SNP distances whose mean r2
    falls in each r2 class (as in the BacGWASim paper)."""
    dist = np.asarray(dist)
    r2 = np.asarray(r2, dtype=float)
    ok = ~np.isnan(r2)
    dist, r2 = dist[ok], r2[ok]

    # mean r2 per distance
    uniq, inv = np.unique(dist, return_inverse=True)
    mean_r2 = np.bincount(inv, weights=r2) / np.bincount(inv)

    edges = distance_edges(max_dist)
    n_bins = len(edges) - 1
    dist_bin = np.clip(np.searchsorted(edges, uniq, side="right") - 1, 0, n_bins - 1)
    n_classes = len(R2_CLASSES) - 1
    r2_class = np.clip(np.searchsorted(R2_CLASSES, mean_r2, side="left") - 1, 0, n_classes - 1)

    # data[c][b] = share of distances in bin b with mean r2 in class c
    data = np.zeros((len(R2_CLASSES) - 1, n_bins))
    for b in range(n_bins):
        in_bin = dist_bin == b
        if in_bin.any():
            data[:, b] = np.bincount(r2_class[in_bin], minlength=len(R2_CLASSES) - 1) / in_bin.sum()

    plt.figure(figsize=(float(figsize.split(",")[0]) / 2.54, float(figsize.split(",")[1]) / 2.54))
    x = np.arange(n_bins)
    bottom = np.zeros(n_bins)
    handles = []
    for c in reversed(range(len(R2_CLASSES) - 1)):  # strongest LD at the bottom
        label = "%g < $R^2$ \u2264 %g" % (R2_CLASSES[c], R2_CLASSES[c + 1])
        if c == 0:
            label = "0 \u2264 $R^2$ \u2264 %g" % R2_CLASSES[1]
        h = plt.bar(
            x, data[c], bottom=bottom, color=colors[c], label=label, edgecolor="white", width=1
        )
        handles.append(h)
        bottom += data[c]

    names = ["[%s, %s[" % (format_kb(a), format_kb(b)) for a, b in zip(edges[:-2], edges[1:-1])]
    names.append("\u2265 %s" % format_kb(edges[-2]))
    plt.xticks(x, names, rotation=45, ha="right", rotation_mode="anchor", fontsize=14)
    plt.yticks(fontsize=14)
    plt.xlabel("Distance (kb)", fontsize=16)
    plt.ylabel("Proportion (mean $R^2$ per SNP distance)", fontsize=15)
    plt.legend(
        handles[::-1],
        [h.get_label() for h in handles[::-1]],
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=2,
        frameon=False,
        fontsize=14,
    )

    ax = plt.gca()
    ax.set_ylim(0, 1)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e5e5e5", linewidth=0.8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    plt.tight_layout()
    plt.savefig(out, dpi=300)


def genome_length_from_vcf(path):
    """Genome length from the ##contig=<...,length=N> header, or None."""
    with open(path) as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            if line.startswith("##contig") and "length=" in line:
                return int(line.split("length=")[1].split(",")[0].split(">")[0])
    return None


def read_vcf_table(path, **kwargs):
    """Read the VCF body as a table, skipping however many '##' header lines there are."""
    with open(path) as fh:
        n_meta = sum(1 for line in fh if line.startswith("##"))
    return pd.read_csv(path, sep="\t", skiprows=n_meta, **kwargs)


# Running LDstackplot
ld = snakemake.input.ld
vcf = snakemake.input.vcf_subset
out = snakemake.output.ld_stackplot
colors = ["#ffe066", "#FF0000", "#a3acff", "#b5ffb9"]  # 0-0.2, 0.2-0.4, 0.4-0.6, 0.6-1

# Loading data
data = np.genfromtxt(ld)
N = data.shape[0]

# SNP positions and genome length (VCF contig header)
pos = read_vcf_table(vcf, usecols=["POS"])["POS"].to_numpy()
genome_length = genome_length_from_vcf(vcf) or int(pos.max())

# All SNP pairs (no self-pairs); straight-line distance along the genome
i, j = np.tril_indices(N, -1)
dist = np.abs(pos[i] - pos[j])
r2 = data[i, j]

LDstackplot(dist, r2, genome_length, out, "16,16", colors)
