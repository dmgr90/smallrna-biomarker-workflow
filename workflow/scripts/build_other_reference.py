"""Build the reference for the RNA-class breakdown.

Every sequence is renamed to "<class>|<original id>", so the class of a hit can be read
straight from the alignment. Classes come from the Ensembl gene biotype; tRNAs come from
GtRNAdb because Ensembl's ncRNA file only holds mitochondrial tRNAs.
"""
import gzip
import re
import sys

BIOTYPE_TO_CLASS = {
    "rRNA": "rRNA",
    "rRNA_pseudogene": "rRNA",
    "Mt_rRNA": "rRNA",
    "Mt_tRNA": "tRNA",
    "snRNA": "snRNA",
    "snoRNA": "snoRNA",
    "scaRNA": "snoRNA",
    "lncRNA": "lncRNA",
    "miRNA": "miRNA_precursor_other",   # miRNA genes or flanks not covered by miRBase hairpins
}


def read_fasta(handle):
    header, seq = None, []
    for line in handle:
        line = line.strip()
        if line.startswith(">"):
            if header:
                yield header, "".join(seq)
            header, seq = line[1:], []
        elif line:
            seq.append(line)
    if header:
        yield header, "".join(seq)


def ensembl_class(header):
    biotype = re.search(r"gene_biotype:(\S+)", header)
    symbol = re.search(r"gene_symbol:(\S+)", header)
    biotype = biotype.group(1) if biotype else "unknown"
    symbol = symbol.group(1) if symbol else ""
    if biotype == "misc_RNA":
        # misc_RNA mixes several families; Y RNA is abundant in plasma and gets its own class
        return "Y_RNA" if symbol.startswith("RNY") or symbol == "Y_RNA" else "misc_RNA"
    return BIOTYPE_TO_CLASS.get(biotype, "other_ncRNA")


def main(ncrna_gz, trna_fa, out_fa):
    n = {}
    with open(out_fa, "w") as out:
        with gzip.open(ncrna_gz, "rt") as fh:
            for header, seq in read_fasta(fh):
                cls = ensembl_class(header)
                out.write(f">{cls}|{header.split()[0]}\n{seq.upper().replace('U', 'T')}\n")
                n[cls] = n.get(cls, 0) + 1
        with open(trna_fa) as fh:
            for header, seq in read_fasta(fh):
                # mature tRNAs carry a 3' CCA that is not in the gene sequence
                out.write(f">tRNA|{header.split()[0]}\n{seq.upper().replace('U', 'T')}CCA\n")
                n["tRNA"] = n.get("tRNA", 0) + 1
    if n.get("tRNA", 0) < 100 or n.get("rRNA", 0) == 0:
        sys.exit(f"Reference looks incomplete ({n}): check the download URLs in config.yaml.")
    print(n, file=sys.stderr)


if __name__ == "__main__":
    sm = snakemake  # noqa: F821
    main(sm.input.ncrna, sm.input.trna, sm.output[0])
