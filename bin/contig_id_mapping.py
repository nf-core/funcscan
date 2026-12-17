#!/usr/bin/env python3

"""
Maps original (pre-annotation) contig IDs to the IDs an annotation tool
(e.g. Prokka, Bakta) assigned them, by matching contig sequence content.

Annotation tools such as Prokka can rename contigs (and drop ones that are
too short), so the sample's taxonomic classification -- run on the original
contigs -- and screening tool hits -- reported against the annotation tool's
renamed contigs -- cannot be joined on contig ID directly. This script
produces the lookup table that bridges the two.

The renamed ID is read from the annotation tool's GenBank (LOCUS name)
output rather than its FASTA headers: Prokka's FASTA/GFF contig IDs can carry
an NCBI "gnl|<centre>|" prefix (added by --centre) that the GenBank LOCUS
name does not, and the GenBank file is what AMPcombi and comBGC key their
own contig IDs on. The FASTA output is still used to match contigs by
sequence content, since GenBank records are given in the same order.
"""

import argparse
import hashlib
import re
from collections import defaultdict

tool_version = "1.1.0"

LOCUS_RE = re.compile(r"^LOCUS\s+(\S+)")


def parse_fasta(path):
    """Yield (header_id, sequence) tuples in file order."""
    header = None
    seq_chunks = []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_chunks)
                header = line[1:].split()[0]
                seq_chunks = []
            else:
                seq_chunks.append(line.strip())
        if header is not None:
            yield header, "".join(seq_chunks)


def parse_gbk_locus_names(path):
    """Yield each record's LOCUS name, in file order."""
    with open(path) as handle:
        for line in handle:
            match = LOCUS_RE.match(line)
            if match:
                yield match.group(1)


def sequence_hash(seq):
    return hashlib.sha256(seq.upper().encode()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version="contig_id_mapping " + tool_version)
    parser.add_argument("--sample", required=True, help="Sample ID, written to the sample_id column.")
    parser.add_argument("--original", required=True, help="Pre-annotation FASTA (the contigs taxonomy was classified on).")
    parser.add_argument("--annotated_fasta", required=True, help="Annotation tool's own nucleotide FASTA output (e.g. Prokka's .fna), same contig order as --annotated_gbk.")
    parser.add_argument("--annotated_gbk", required=True, help="Annotation tool's own GenBank output (e.g. Prokka's .gbk), same contig order as --annotated_fasta.")
    parser.add_argument("--output", required=True, help="Output TSV path.")
    args = parser.parse_args()

    annotated_by_hash = defaultdict(list)
    for (_, seq), locus_name in zip(parse_fasta(args.annotated_fasta), parse_gbk_locus_names(args.annotated_gbk)):
        annotated_by_hash[sequence_hash(seq)].append(locus_name)

    with open(args.output, "w") as out:
        out.write("sample_id\tcontig_id\tannotation_contig_id\n")
        for header, seq in parse_fasta(args.original):
            candidates = annotated_by_hash.get(sequence_hash(seq), [])
            # Sequences can be duplicated (e.g. repeated plasmids); hand out
            # matches in file order so each annotated contig is used once.
            annotation_id = candidates.pop(0) if candidates else ""
            out.write(f"{args.sample}\t{header}\t{annotation_id}\n")


if __name__ == "__main__":
    main()
