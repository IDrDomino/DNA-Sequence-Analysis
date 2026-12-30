#!/usr/bin/env python3
"""DNA Sequence Analysis.

Exploratory analysis of a DNA sequence, developed and run on the
SARS-CoV-2 (COVID-19) genome from the Kaggle dataset in dataset.md.

The script provides:
    - a color-coded terminal representation of DNA and protein sequences
      (bases grouped in tens; amino acids colored by property)
    - nucleotide composition (percentage of A, C, G and T)
    - GC-content, calculated with Biopython's SeqUtils.GC
    - tri-nucleotide (trimer) composition counts and normalized
      frequencies

Usage:
    python dna_sequence_analysis.py SEQUENCE_FILE [--plot]

SEQUENCE_FILE may be a FASTA file or a plain-text file containing only
the sequence. Run it on the COVID-19 genome from the Kaggle dataset
linked in dataset.md to reproduce the results in the README:
29,845 nucleotides, GC% 37.97.
"""

import argparse

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from Bio import SeqIO
from Bio.SeqUtils import GC
from colorama import Back, Style


def ten_nucleotide_seq(genome):
    genes = []
    for ix, char in enumerate(genome):
        if ix != 0 and ix % 10 == 0:
            genes.append(' ')
        genes.append(char)
    return ''.join(genes)


# color code to represent genome sequences
nu_clr_switcher = {
    # standard color-codes
    'A': Back.GREEN,
    'C': Back.YELLOW,
    'G': Back.RED,
    'T': Back.BLUE,
    ' ': Style.RESET_ALL
}

protein_clr_switcher = {
    # color-code by protein family's polarity
    'A': Back.BLUE,
    'V': Back.BLUE,
    'I': Back.BLUE,
    'L': Back.BLUE,
    'M': Back.BLUE,
    'F': Back.BLUE,
    'Y': Back.CYAN,
    'W': Back.BLUE,
    'H': Back.CYAN,
    'R': Back.RED,
    'K': Back.RED,
    'N': Back.GREEN,
    'Q': Back.GREEN,
    'E': Back.MAGENTA,
    'D': Back.MAGENTA,
    'S': Back.GREEN,
    'T': Back.GREEN,
    'G': Back.YELLOW,
    'P': Back.YELLOW,
    'C': Back.BLUE,
    ' ': Style.RESET_ALL
}


def seq_repr(genome_str, strand='dna'):
    if strand == 'dna':
        genome_str = ten_nucleotide_seq(genome=genome_str)
        line_break_cntr = 0
        for i in range(len(genome_str)):
            if genome_str[i] == ' ':
                line_break_cntr += 1
                if line_break_cntr > 0 and line_break_cntr % 6 == 0:
                    text = "\n"
                else:
                    text = nu_clr_switcher[genome_str[i]] + genome_str[i]
            else:
                text = nu_clr_switcher[genome_str[i]] + genome_str[i]
            print(text, end="")
        Style.RESET_ALL
    if strand == 'protein':
        for i in range(len(genome_str)):
            if genome_str[i] in protein_clr_switcher:
                if genome_str[i] == 'S' and genome_str[i + 1:i + 4] == 'TOP':
                    text = Style.RESET_ALL + 'S'
                elif genome_str[i] == 'T' and genome_str[i - 1] == 'S' and genome_str[i + 1:i + 3] == 'OP':
                    text = Style.RESET_ALL + 'T'
                elif genome_str[i] == 'P' and genome_str[i - 3:i] == 'STO':
                    text = Style.RESET_ALL + 'P'
                else:
                    text = protein_clr_switcher[genome_str[i]] + genome_str[i]
            else:
                Style.RESET_ALL
                text = genome_str[i]
            print(text, end="")


def nucleotides_composition(seq):
    nucleotides = {'A': 0, 'C': 0, 'G': 0, 'T': 0}
    for n in nucleotides:
        nucleotides[n] = seq.count(n) / len(seq) * 100
    return nucleotides


# tri-nucleotide compositions
trimers = ["AAA", "AAC", "AAG", "AAT", "ACA", "ACC", "ACG", "ACT", "AGA", "AGC", "AGG", "ATA", "ATC", "ATG", "CAA",
           "CAC", "CAG", "CCA", "CCC", "CCG", "CGA", "CGC", "CTA", "CTC", "GAA", "GAC", "GCA", "GCC", "GGA", "GTA",
           "TAA", "TCA"]


def trimer_composition(genome):
    trimer_dict = dict()
    for trimer in trimers:
        trimer_dict[trimer] = genome.count(trimer)
    return trimer_dict


def load_sequence(path):
    """Read a sequence from a FASTA file, or from a plain-text file."""
    try:
        records = list(SeqIO.parse(path, "fasta"))
        if records:
            return str(records[0].seq).upper()
    except Exception:
        pass
    with open(path) as handle:
        return "".join(handle.read().split()).upper()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sequence_file",
                        help="FASTA or plain-text file containing the DNA sequence")
    parser.add_argument("--plot", action="store_true",
                        help="Also show the composition bar plots")
    args = parser.parse_args()

    ncov_dna = load_sequence(args.sequence_file)

    print("COVID-19 genome: ")
    seq_repr(ncov_dna[0:300])
    print()

    print("Total Number of Nucleotides:", len(ncov_dna))

    ndict = nucleotides_composition(ncov_dna)
    print(ndict)

    ndf = pd.DataFrame.from_dict(ndict, orient='index')
    ndf = ndf.reset_index()
    ndf = ndf.rename(columns={"index": "Nucleotide", 0: "Composition"})

    print(f"GC% :{GC(ncov_dna)}")

    composition = trimer_composition(ncov_dna)
    total_composition = sum(composition.values())
    norm_freq = [count / total_composition for count in composition.values()]
    print(composition)
    print(total_composition)
    print(norm_freq)

    tri = pd.DataFrame.from_dict(composition, orient='index')
    tri = tri.reset_index()
    tri = tri.rename(columns={"index": "trimer", 0: "count"})

    if args.plot:
        ax = sns.barplot(x="Nucleotide", y="Composition", data=ndf)
        plt.show()

        fig_dims = (12, 8)
        fig, ax = plt.subplots(figsize=fig_dims)
        sns.barplot(x="count", y="trimer", ax=ax, data=tri)
        plt.show()


if __name__ == "__main__":
    main()
