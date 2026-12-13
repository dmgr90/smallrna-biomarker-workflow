"""Assign each read to one RNA class from Bowtie SAM output (stdin).

A short read can match sequences of several classes equally well, for example an rRNA
fragment that also sits inside a lncRNA transcript. The read then goes to the class that
comes first in PRIORITY: abundant, well-defined structural RNAs before broad categories.
Reads without any hit are reported as "unassigned".
"""
import argparse
import sys
from collections import Counter
from itertools import groupby

PRIORITY = ["rRNA", "tRNA", "Y_RNA", "snRNA", "snoRNA", "misc_RNA",
            "miRNA_precursor_other", "lncRNA", "other_ncRNA"]
RANK = {c: i for i, c in enumerate(PRIORITY)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", required=True)
    args = ap.parse_args()

    counts = Counter()
    records = (l.rstrip("\n").split("\t") for l in sys.stdin if not l.startswith("@"))
    for _, group in groupby(records, key=lambda f: f[0]):
        classes = {f[2].split("|")[0] for f in group if not int(f[1]) & 4}
        if classes:
            counts[min(classes, key=lambda c: RANK.get(c, len(RANK)))] += 1
        else:
            counts["unassigned"] += 1

    with open(args.counts, "w") as out:
        for cls in PRIORITY + ["unassigned"]:
            out.write(f"{cls}\t{counts[cls]}\n")


if __name__ == "__main__":
    main()
