"""Count reads per mature miRNA from Bowtie SAM output (read from stdin).

Rules, kept simple and explicit:
1. An alignment supports a mature miRNA if it overlaps it by at least --min-overlap nt.
2. A read can align equally well to several hairpins (e.g. let-7a-1/-2/-3). If all hits point
   to the same mature miRNA, it counts once for that miRNA.
3. If the hits point to different mature miRNAs with identical or near-identical sequence
   (e.g. miR-199a-3p and miR-199b-3p), the read counts once for a merged feature named
   "A|B". We cannot tell the origin, and dropping those reads would lose real signal.
4. Each read counts exactly once, so counts stay integers as DESeq2 expects.
"""
import argparse
import sys
from collections import Counter, defaultdict
from itertools import groupby


def load_coords(path):
    coords = defaultdict(list)
    with open(path) as fh:
        next(fh)
        for line in fh:
            hairpin, start, end, mature = line.rstrip("\n").split("\t")
            coords[hairpin].append((int(start), int(end), mature))
    return coords


def best_matures(coords, hairpin, start, end, min_overlap):
    """All mature miRNAs sharing the largest overlap with the alignment (ties are kept)."""
    best, best_ov = [], 0
    for m_start, m_end, mature in coords.get(hairpin, ()):
        ov = min(end, m_end) - max(start, m_start)
        if ov > best_ov:
            best, best_ov = [mature], ov
        elif ov == best_ov and ov > 0:
            best.append(mature)
    return best if best_ov >= min_overlap else []


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--coords", required=True)
    ap.add_argument("--min-overlap", type=int, default=15)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--stats", required=True)
    args = ap.parse_args()

    coords = load_coords(args.coords)
    counts, stats = Counter(), Counter()

    records = (l.rstrip("\n").split("\t") for l in sys.stdin if not l.startswith("@"))
    for _, group in groupby(records, key=lambda f: f[0]):
        stats["reads_in"] += 1
        hits = set()
        aligned = False
        for f in group:
            if int(f[1]) & 4:  # SAM flag 4 = unaligned
                continue
            aligned = True
            start = int(f[3]) - 1  # SAM positions are 1-based
            hits.update(best_matures(coords, f[2], start, start + len(f[9]), args.min_overlap))
        if not aligned:
            stats["unaligned"] += 1
        elif not hits:
            stats["aligned_outside_mature"] += 1  # e.g. loop or precursor fragments
        else:
            counts["|".join(sorted(hits))] += 1
            stats["assigned_unique" if len(hits) == 1 else "assigned_merged"] += 1

    with open(args.counts, "w") as out:
        for name in sorted(counts):
            out.write(f"{name}\t{counts[name]}\n")
    with open(args.stats, "w") as out:
        for key in ("reads_in", "unaligned", "aligned_outside_mature", "assigned_unique", "assigned_merged"):
            out.write(f"{key}\t{stats[key]}\n")


if __name__ == "__main__":
    main()
