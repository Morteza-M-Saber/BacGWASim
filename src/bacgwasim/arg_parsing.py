import os
import re


def read_user_tree(path):
    """Check a user tree's tips and return its number of tips.

    Tips must be the integers 0..N-1, each once. Binary, rooted and
    ultrametric checks are done by SimBac (-t).
    """
    if not os.path.isfile(path):
        raise ValueError("--user-tree: file not found: %s" % path)
    with open(path) as fh:
        newick = fh.read()
    if ";" not in newick:
        raise ValueError("--user-tree: not a Newick tree (no ';'): %s" % path)
    tips = re.findall(r"[(,]\s*([^\s(),:;]+)\s*:", newick.split(";")[0])
    if not tips or not all(t.isdigit() for t in tips):
        raise ValueError("--user-tree: tip labels must be integers 0..N-1 (with branch lengths)")
    if sorted(int(t) for t in tips) != list(range(len(tips))):
        raise ValueError("--user-tree: tip labels must be 0..N-1, each exactly once")
    return len(tips)


def parsing_config(config):

    # Must be percentages
    are_percentages_exclusive = [
        "mutation_rate",
        "recomb_rate",
        "maf",
        "causal_maf_min",
        "causal_maf_max",
        "disease_prevalence",
        "ld_maf",
    ]

    are_percentages_inclusive = ["causal_ld_max", "heritability"]

    for param in are_percentages_exclusive:
        is_percentage_exclusive(param, config[param])

    for param in are_percentages_inclusive:
        is_percentage_inclusive(param, config[param])

    # effect_size_odr: comma-separated positive numbers (odds ratios);
    # num_causal_var must be a multiple of how many there are
    try:
        odds_ratios = [float(x) for x in str(config["effect_size_odr"]).split(",")]
    except ValueError:
        raise ValueError(
            "--effect-size-odr must be comma-separated numbers, e.g. 2,3,1.5"
        ) from None
    if any(odr <= 0 for odr in odds_ratios):
        raise ValueError("--effect-size-odr values (odds ratios) must be > 0")
    if config["num_causal_var"] % len(odds_ratios):
        raise ValueError(
            "--num-causal-var (%d) must be a multiple of the number of "
            "--effect-size-odr values (%d)" % (config["num_causal_var"], len(odds_ratios))
        )

    # random_seed must be a non-negative int (numpy seeding)
    if not isinstance(config["random_seed"], int) or config["random_seed"] < 0:
        raise ValueError("--random-seed must be a non-negative integer")

    # num_var must be non-null int or -1
    if (config["num_var"] == 0) or (config["num_var"] < -1):
        raise ValueError("--number-var must be a non-null int, or -1")

    # case + control < num_species; GCTA needs >= 10 of each
    if config["phen_type"] == "cc":
        if config["case"] < 10 or config["control"] < 10:
            raise ValueError("--case and --control must each be at least 10 (GCTA)")
        if config["case"] + config["control"] > config["num_species"]:
            raise ValueError("--num-species must be bigger than the sum of --case and --control")

    # causal_maf_min must be smaller than causal_maf_max
    if config["causal_maf_min"] >= config["causal_maf_max"]:
        raise ValueError("--causal-maf-min must be smaller than --causal-maf-max")

    # plot_ld must be a bool
    if config["plot_ld"] not in [True, False]:
        raise ValueError("--plot-ld must be True or False")


def is_percentage_exclusive(param, val):
    if (val <= 0) or (val >= 1):
        raise ValueError(param + " value must be between 0 and 1 (exclusive, ]0-1[)")


def is_percentage_inclusive(param, val):
    if (val < 0) or (val > 1):
        raise ValueError(param + " value must be between 0 and 1 (inclusive, [0-1])")


def config2file(config, template="configfile_template.yaml"):
    template_file = os.path.join(os.path.dirname(__file__), template)
    with open(template_file, "r") as file:
        template_data = file.read()

    for key, val in config.items():
        text = "null" if val is None else str(val)
        template_data = template_data.replace("$" + key.upper(), text)

    os.makedirs(config["output_dir"], exist_ok=True)
    template_output = os.path.join(config["output_dir"], "configfile.yaml")
    with open(template_output, "w") as file:
        file.write(template_data)
