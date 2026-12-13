"""Prepare the mapping reference from miRBase.

miRBase stores RNA (with U) for all species. Sequencers report DNA (with T), so we convert,
keep one species, and record where each mature miRNA sits inside its hairpin precursor.
Reads are later mapped to hairpins and assigned to the mature miRNA they overlap. Mapping to
hairpins instead of the ~22 nt mature sequences lets isomiRs (reads a few nt longer or
shifted) still align.
"""
import sys


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if name:
        yield name, "".join(seq)


def main(hairpin_fa, mature_fa, species, out_fasta, out_coords):
    prefix = species + "-"
    hairpins = {n: s.upper().replace("U", "T") for n, s in read_fasta(hairpin_fa) if n.startswith(prefix)}
    matures = {n: s.upper().replace("U", "T") for n, s in read_fasta(mature_fa) if n.startswith(prefix)}
    if not hairpins or not matures:
        sys.exit(f"No {species} sequences found: check the miRBase download.")

    with open(out_fasta, "w") as fa:
        for name, seq in hairpins.items():
            fa.write(f">{name}\n{seq}\n")

    n = 0
    with open(out_coords, "w") as out:
        out.write("hairpin\tstart\tend\tmature\n")  # 0-based start, end exclusive
        for h_name, h_seq in hairpins.items():
            for m_name, m_seq in matures.items():
                pos = h_seq.find(m_seq)
                while pos != -1:
                    out.write(f"{h_name}\t{pos}\t{pos + len(m_seq)}\t{m_name}\n")
                    n += 1
                    pos = h_seq.find(m_seq, pos + 1)
    print(f"{len(hairpins)} hairpins, {len(matures)} mature miRNAs, {n} placements", file=sys.stderr)


if __name__ == "__main__":
    sm = snakemake  # noqa: F821  (injected by Snakemake's script: directive)
    main(sm.input.hairpin, sm.input.mature, sm.config["species"], sm.output.fasta, sm.output.coords)
