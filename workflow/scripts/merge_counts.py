"""Join the per-sample count files into one miRNA x sample matrix."""
from pathlib import Path

import pandas as pd

sm = snakemake  # noqa: F821

def sample_name(path):
    return Path(path).name.split(".")[0]

counts = {sample_name(p): pd.read_csv(p, sep="\t", header=None, index_col=0)[1] for p in sm.input.counts}
matrix = pd.DataFrame(counts).fillna(0).astype(int).sort_index()
matrix.index.name = "mirna"
matrix.to_csv(sm.output.counts, sep="\t")

stats = {sample_name(p): pd.read_csv(p, sep="\t", header=None, index_col=0)[1] for p in sm.input.stats}
stats = pd.DataFrame(stats).T
stats["pct_assigned"] = (100 * (stats["assigned_unique"] + stats["assigned_merged"]) / stats["reads_in"]).round(1)
stats.index.name = "sample"
stats.to_csv(sm.output.stats, sep="\t")
