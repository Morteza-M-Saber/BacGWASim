"""Linkage disequilibrium (LD) plots: LD map and LD-decay stacked bars.

Used by the simulation workflow (modules/ld) and by ``BacGWASim ld`` for any
haploid bacterial VCF (e.g. from snippy-core, snp-sites or bcftools).
"""

import argparse
import os
import shutil
import subprocess
import sys
from collections import Counter
from operator import itemgetter

import matplotlib

matplotlib.use("Agg")
import matplotlib as mpl  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

R2_CLASSES = [0, 0.2, 0.4, 0.6, 1]  # r2 classes as in the BacGWASim paper, plus 0-0.2
CLASS_COLORS = ["#ffe066", "#FF0000", "#a3acff", "#b5ffb9"]  # 0-0.2, 0.2-0.4, 0.4-0.6, 0.6-1
DIST_EDGES = [0, 50, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000]
DIST_EDGES += [10**6 * k for k in (1, 2, 5, 10, 20)]
PLINK_CHROM = "25"  # plink accepts haploid calls on this code


# ---------------------------------------------------------------- VCF helpers
def read_vcf_table(path, **kwargs):
    """Read the VCF body as a table, skipping however many '##' header lines there are."""
    with open(path) as fh:
        n_meta = sum(1 for line in fh if line.startswith("##"))
    return pd.read_csv(path, sep="\t", skiprows=n_meta, **kwargs)


def contig_lengths(path):
    """{contig: length} from ##contig=<ID=...,length=...> header lines."""
    lengths = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            if line.startswith("##contig=<"):
                fields = dict(
                    kv.split("=", 1) for kv in line.strip()[10:-1].split(",") if "=" in kv
                )
                if "ID" in fields and "length" in fields:
                    lengths[fields["ID"]] = int(fields["length"])
    return lengths


def genome_length_from_vcf(path, contig=None):
    """Genome length from the VCF contig header (first contig, or `contig`), or None."""
    lengths = contig_lengths(path)
    if contig is not None:
        return lengths.get(contig)
    return next(iter(lengths.values()), None)


def subset_vcf(vcf_in, out, snp_limit, rng):
    """Write at most `snp_limit` randomly chosen SNPs (sorted by position) with the
    chromosome renamed to PLINK_CHROM, so plink accepts haploid genotypes."""
    with open(vcf_in) as fh:
        lines = fh.readlines()
    header = [line for line in lines if line.startswith("#")]
    body = lines[len(header) :]
    with open(out, "w") as txt:
        txt.writelines(header)
        if len(body) <= int(snp_limit):
            chosen = [line.split("\t") for line in body]
        else:
            chosen = [line.split("\t") for line in rng.choice(body, int(snp_limit), replace=False)]
            for snp in chosen:
                snp[1] = int(snp[1])
            chosen = sorted(chosen, key=itemgetter(1))
        for snp in chosen:
            snp[0] = PLINK_CHROM
            txt.write("\t".join(map(str, snp)))


def plink_r2(vcf_subset, out_prefix, threads=1, log=None):
    """r2 matrix (plink --r2 square0) for the SNPs in `vcf_subset`."""
    cmd = ["plink", "--vcf", vcf_subset, "--double-id", "--r2", "square0"]
    cmd += ["--out", out_prefix, "--threads", str(threads)]
    with open(log or os.devnull, "w") as fh:
        subprocess.run(cmd, check=True, stdout=fh, stderr=subprocess.STDOUT)
    return np.genfromtxt(out_prefix + ".ld")


# ---------------------------------------------------------------- LD decay
def format_kb(num):
    if num >= 1000 or num == 0:
        return str(int(num / 1000))
    return str(num / 1000)


def distance_edges(max_dist):
    """Bin edges up to max_dist; the last bin is open-ended (>= its lower edge)."""
    edges = [e for e in DIST_EDGES if e < max_dist]
    return edges + [max_dist]


def snp_pairs(r2, pos):
    """Distance (straight line along the genome) and r2 for all SNP pairs (no self-pairs)."""
    pos = np.asarray(pos)
    i, j = np.tril_indices(len(pos), -1)
    return np.abs(pos[i] - pos[j]), r2[i, j]


def decay_bins(dist, r2, max_dist):
    """Per distance bin: share of SNP distances whose mean r2 falls in each r2 class
    (as in the BacGWASim paper), plus pair counts and the mean r2 over SNP pairs."""
    dist = np.asarray(dist)
    r2 = np.asarray(r2, dtype=float)
    ok = ~np.isnan(r2)
    dist, r2 = dist[ok], r2[ok]

    uniq, inv = np.unique(dist, return_inverse=True)
    mean_r2 = np.bincount(inv, weights=r2) / np.bincount(inv)

    edges = distance_edges(max_dist)
    n_bins = len(edges) - 1
    n_classes = len(R2_CLASSES) - 1
    dist_bin = np.clip(np.searchsorted(edges, uniq, side="right") - 1, 0, n_bins - 1)
    r2_class = np.clip(np.searchsorted(R2_CLASSES, mean_r2, side="left") - 1, 0, n_classes - 1)
    pair_bin = np.clip(np.searchsorted(edges, dist, side="right") - 1, 0, n_bins - 1)

    shares = np.zeros((n_classes, n_bins))
    n_dist = np.zeros(n_bins, dtype=int)
    for b in range(n_bins):
        in_bin = dist_bin == b
        n_dist[b] = in_bin.sum()
        if n_dist[b]:
            shares[:, b] = np.bincount(r2_class[in_bin], minlength=n_classes) / n_dist[b]
    n_pairs = np.bincount(pair_bin, minlength=n_bins)
    sum_r2 = np.bincount(pair_bin, weights=r2, minlength=n_bins)
    with np.errstate(invalid="ignore", divide="ignore"):
        pair_mean = np.where(n_pairs > 0, sum_r2 / np.maximum(n_pairs, 1), np.nan)
    return edges, shares, n_dist, n_pairs, pair_mean


def bin_labels(edges):
    names = ["[%s, %s[" % (format_kb(a), format_kb(b)) for a, b in zip(edges[:-2], edges[1:-1])]
    return names + ["\u2265 %s" % format_kb(edges[-2])]


def write_decay_table(dist, r2, max_dist, out):
    """CSV with one row per distance bin (for comparing populations or simulations)."""
    edges, shares, n_dist, n_pairs, pair_mean = decay_bins(dist, r2, max_dist)
    table = pd.DataFrame(
        {
            "distance_bin_kb": bin_labels(edges),
            "start_bp": edges[:-1],
            "end_bp": edges[1:],
            "n_snp_pairs": n_pairs,
            "n_distances": n_dist,
            "mean_r2_pairs": np.round(pair_mean, 4),
        }
    )
    for c in range(len(R2_CLASSES) - 1):
        name = "share_r2_%g_%g" % (R2_CLASSES[c], R2_CLASSES[c + 1])
        table[name] = np.round(shares[c], 4)
    table.to_csv(out, index=False)
    return table


def plot_ld_decay(dist, r2, max_dist, out, figsize="26,16", colors=CLASS_COLORS):
    """Stacked bars: for each distance bin, the share of SNP distances whose mean r2
    falls in each r2 class (as in the BacGWASim paper)."""
    edges, shares, _, _, _ = decay_bins(dist, r2, max_dist)
    n_bins = len(edges) - 1
    with plt.rc_context({"font.family": "serif"}):
        plt.figure(
            figsize=(float(figsize.split(",")[0]) / 2.54, float(figsize.split(",")[1]) / 2.54)
        )
        x = np.arange(n_bins)
        bottom = np.zeros(n_bins)
        handles = []
        for c in reversed(range(len(R2_CLASSES) - 1)):  # strongest LD at the bottom
            label = "%g < $R^2$ < %g" % (R2_CLASSES[c], R2_CLASSES[c + 1])
            h = plt.bar(
                x,
                shares[c],
                bottom=bottom,
                color=colors[c],
                label=label,
                edgecolor="white",
                width=1,
            )
            handles.append(h)
            bottom += shares[c]

        plt.xticks(x, bin_labels(edges), rotation="vertical", fontsize=20)
        plt.yticks(fontsize=20)
        plt.xlabel("Distance (kb)", fontsize=22)
        plt.ylabel("Proportion of SNP distances", fontsize=22)
        plt.legend(
            handles[::-1],
            [h.get_label() for h in handles[::-1]],
            loc="center left",
            bbox_to_anchor=(1.01, 0.5),
            fontsize=18,
            frameon=False,
            title="Mean $R^2$",
            title_fontsize=19,
        )
        ax = plt.gca()
        ax.set_ylim(0, 1)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e5e5e5", linewidth=0.8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        plt.tight_layout()
        plt.savefig(out, dpi=300)
        plt.close()


def decay_curve(dist, r2, max_dist, bins_per_decade=8, min_pairs=20):
    """Mean r2 over SNP pairs in log-spaced distance bins (bins with < min_pairs dropped).
    Returns bin centres (bp), mean r2 and pair counts."""
    dist = np.asarray(dist, dtype=float)
    r2 = np.asarray(r2, dtype=float)
    ok = ~np.isnan(r2) & (dist >= 1)
    dist, r2 = dist[ok], r2[ok]
    top = max(float(max_dist), dist.max() if len(dist) else 1.0, 10.0)
    edges = np.unique(
        np.logspace(0, np.log10(top), int(np.ceil(np.log10(top) * bins_per_decade)) + 1)
    )
    b = np.clip(np.searchsorted(edges, dist, side="right") - 1, 0, len(edges) - 2)
    n = np.bincount(b, minlength=len(edges) - 1)
    s = np.bincount(b, weights=r2, minlength=len(edges) - 1)
    keep = n >= min_pairs
    centres = np.sqrt(edges[:-1] * edges[1:])
    return centres[keep], s[keep] / n[keep], n[keep]


def plot_ld_decay_curve(dist, r2, max_dist, out, figsize="26,16", color="#1f4e9c"):
    """Mean r2 over SNP pairs against distance (log scale), the usual LD-decay curve."""
    x, y, _ = decay_curve(dist, r2, max_dist)
    with plt.rc_context({"font.family": "serif"}):
        plt.figure(
            figsize=(float(figsize.split(",")[0]) / 2.54, float(figsize.split(",")[1]) / 2.54)
        )
        plt.plot(x, y, "-o", color=color, linewidth=2.5, markersize=7)
        ax = plt.gca()
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(
            mpl.ticker.FuncFormatter(lambda v, _: format_kb(v) if v >= 1 else "")
        )
        ax.set_ylim(0, max(0.05, float(np.nanmax(y)) * 1.1) if len(y) else 1)
        plt.xticks(fontsize=20)
        plt.yticks(fontsize=20)
        plt.xlabel("Distance (kb)", fontsize=22)
        plt.ylabel("Mean $R^2$ of SNP pairs", fontsize=22)
        ax.set_axisbelow(True)
        ax.grid(color="#e5e5e5", linewidth=0.8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        plt.tight_layout()
        plt.savefig(out, dpi=300)
        plt.close()


# ---------------------------------------------------------------- LD map
def plot_ld_map(r2, snps, genome_length, out):
    """Triangle of r2 between SNP pairs, with SNP positions marked on the genome bar."""
    data = r2
    N = data.shape[0]
    im_width, im_height = 20, 12

    fig = plt.figure(figsize=(im_width, im_height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis("equal")
    ax.set(xlim=(0, 1), ylim=(0, 0.6))

    pad_x = 0.025
    width = (1 - 2 * pad_x) / (N)
    square_area = (im_width * 72 * (1 - pad_x * 2) / N / 2) ** 2 * np.pi
    x_grid = pad_x
    y_grid = 0.5
    gap = 0.04
    y_gen = y_grid + gap

    cmap = plt.cm.Reds
    cmaplist = [cmap(i) for i in range(cmap.N)]
    cmap = mpl.colors.LinearSegmentedColormap.from_list("Custom cmap", cmaplist, 11)
    bounds = np.linspace(0, 1, 11)
    norm = mpl.colors.BoundaryNorm(bounds, cmap.N)

    r2_mat_coord = [
        [li, col] for line in range(N) for li, col in zip(range(line, N), range(0, N - line))
    ]
    r2_pos = [
        (x_grid + (i + j + 1) * width / 2, y_grid - (i - j + 1) * width / 2)
        for (i, j) in r2_mat_coord
    ]
    colors = [cmap(norm(data[i, j])) for (i, j) in r2_mat_coord]
    collection = mpl.collections.RegularPolyCollection(
        numsides=4,
        rotation=0,
        sizes=(square_area,),
        facecolors=colors,
        linewidths=(1,),
        offsets=r2_pos,
        offset_transform=ax.transData,
    )
    ax.add_collection(collection)

    genome_width = 1 - 2 * pad_x
    rect = mpl.patches.Rectangle(
        (pad_x, y_gen), height=0.035, width=genome_width, facecolor="w", edgecolor="k", linewidth=2
    )
    ax.add_artist(rect)

    mutation_step = genome_width / genome_length
    mutations = [
        [
            (pad_x + (snp + 1.5) * mutation_step, y_gen),
            (pad_x + (snp + 1.5) * mutation_step, y_gen + 0.035),
        ]
        for snp in snps
    ]
    ax.add_collection(mpl.collections.LineCollection(mutations, linewidth=0.5, color="k"))

    links = [
        [
            (x_grid + i * width + width / 4, y_grid - width / 8),
            (x_grid + i * width + width / 4, y_grid + gap / 8),
            (pad_x + (snp + 1.5) * mutation_step, y_gen - gap / 30),
        ]
        for i, snp in enumerate(snps)
    ]
    ax.add_collection(mpl.collections.LineCollection(links, linewidth=0.25, color="k"))

    a = np.array([[0, 1]])
    img = plt.imshow(a, cmap=cmap)
    img.set_visible(False)
    cax = plt.axes([0.05, 0.075, 0.2, 0.030])
    cax.set_title("Linkage Disequilibrium (R$^2$)", fontsize=16, fontweight="bold")
    cbar = plt.colorbar(orientation="horizontal", cax=cax)
    cbar.set_ticks([0, 0.5, 1])
    cbar.set_ticklabels([0, 0.5, 1])
    cax.tick_params(axis="x", labelsize=14)
    cbar.outline.set_linewidth(2)

    plt.savefig(out)
    plt.close(fig)


# ---------------------------------------------------------------- BacGWASim ld
def _contig_counts(vcf):
    """Number of records per CHROM (streams the VCF with bcftools)."""
    res = subprocess.run(
        ["bcftools", "query", "-f", "%CHROM\\n", vcf], check=True, capture_output=True, text=True
    )
    return Counter(res.stdout.split())


def run_ld(
    vcf,
    output_dir,
    ld_maf=0.1,
    snp_limit=1000,
    seed=1487,
    contig=None,
    genome_length=None,
    threads=1,
):
    """LD map, LD-decay plot and table for a haploid bacterial VCF."""
    for tool in ("bcftools", "plink"):
        if shutil.which(tool) is None:
            raise RuntimeError("%s not found on PATH" % tool)
    os.makedirs(output_dir, exist_ok=True)
    out = lambda name: os.path.join(output_dir, name)  # noqa: E731

    counts = _contig_counts(vcf)
    if not counts:
        raise ValueError("no variant records in %s" % vcf)
    if contig is None:
        contig = counts.most_common(1)[0][0]
        if len(counts) > 1:
            print(
                "VCF has %d contigs; using %s (most variants). Choose another with --contig."
                % (len(counts), contig)
            )
    elif contig not in counts:
        raise ValueError("contig %s not in VCF (found: %s)" % (contig, ", ".join(counts)))

    # biallelic SNPs on one contig with minor allele frequency >= ld_maf
    filtered = out("ld_filtered.vcf")
    subprocess.run(
        ["bcftools", "view", "-t", contig, "-m2", "-M2", "-v", "snps",
         "-q", "%s:minor" % ld_maf, "-Ov", "-o", filtered, vcf],
        check=True,
    )  # fmt: skip
    n_snps = sum(1 for line in open(filtered) if not line.startswith("#"))
    if n_snps < 2:
        os.remove(filtered)
        raise ValueError("fewer than 2 SNPs left after filtering (MAF >= %s)" % ld_maf)

    if genome_length is None:
        genome_length = genome_length_from_vcf(filtered, contig)
    pos_all = read_vcf_table(filtered, usecols=["POS"])["POS"].to_numpy()
    if genome_length is None:
        genome_length = int(pos_all.max())
        print("No contig length in the VCF header; using last SNP position %d" % genome_length)

    subset = out("ld_snps.vcf")
    subset_vcf(filtered, subset, snp_limit, np.random.default_rng(seed))
    os.remove(filtered)

    r2 = plink_r2(subset, out("ld_plink"), threads, log=out("ld_plink.log"))
    for ext in (".ld", ".nosex"):
        if os.path.exists(out("ld_plink" + ext)):
            os.remove(out("ld_plink" + ext))
    pos = read_vcf_table(subset, usecols=["POS"])["POS"].to_numpy()
    dist, pair_r2 = snp_pairs(r2, pos)

    plot_ld_map(r2, pos, genome_length, out("ld_plot.png"))
    plot_ld_decay(dist, pair_r2, genome_length, out("ld_stackplot.png"))
    plot_ld_decay_curve(dist, pair_r2, genome_length, out("ld_decay_curve.png"))
    write_decay_table(dist, pair_r2, genome_length, out("ld_decay.csv"))
    print(
        "Contig %s (%d bp): %d SNPs with MAF >= %s, %d used for LD. Outputs in %s"
        % (contig, genome_length, n_snps, ld_maf, len(pos), output_dir)
    )
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="BacGWASim ld",
        description=(
            "Plot linkage disequilibrium (LD map, LD-decay plot and table) for a haploid "
            "bacterial VCF, e.g. SNPs called against one reference genome."
        ),
    )
    parser.add_argument("--vcf", required=True, metavar="FILE", help="Input VCF (.vcf or .vcf.gz)")
    parser.add_argument("--output-dir", required=True, metavar="DIR", help="Output directory")
    parser.add_argument(
        "--ld-maf", type=float, default=0.1, metavar="]0-0.5]",
        help="Minimum minor allele frequency of SNPs used (default 0.1)",
    )  # fmt: skip
    parser.add_argument(
        "--snp-limit", type=int, default=1000, metavar="INT",
        help="Number of SNPs randomly sampled for LD (default 1000)",
    )  # fmt: skip
    parser.add_argument(
        "--random-seed", type=int, default=1487, metavar="INT",
        help="Seed for the SNP sample (default 1487)",
    )  # fmt: skip
    parser.add_argument(
        "--contig",
        metavar="NAME",
        help="Contig/chromosome to use (default: the one with most SNPs)",
    )
    parser.add_argument(
        "--genome-length", type=int, metavar="INT",
        help="Length of that contig in bp (default: from the VCF header)",
    )  # fmt: skip
    parser.add_argument("--threads", type=int, default=1, metavar="INT", help="Threads for plink")
    args = parser.parse_args(argv)
    if not 0 < args.ld_maf <= 0.5:
        parser.error("--ld-maf must be in ]0, 0.5]")
    if args.snp_limit < 2:
        parser.error("--snp-limit must be at least 2")
    if not os.path.exists(args.vcf):
        parser.error("VCF not found: %s" % args.vcf)
    try:
        return run_ld(
            args.vcf, args.output_dir, args.ld_maf, args.snp_limit, args.random_seed,
            args.contig, args.genome_length, args.threads,
        )  # fmt: skip
    except (ValueError, RuntimeError, subprocess.CalledProcessError) as err:
        print("BacGWASim ld: error: %s" % err, file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
