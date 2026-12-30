# DNA Sequence Analysis

Exploratory analysis of a DNA sequence in Python, developed and run on the SARS-CoV-2 (COVID-19) genome. The project visualizes a sequence with color-coded bases, measures its nucleotide and tri-nucleotide composition, and calculates GC-content, using Biopython, NumPy, and Pandas.

## What it does

- **Color-coded sequence representation** — prints a DNA sequence in the terminal with each base colored (A green, C yellow, G red, T blue), grouped in tens for readability, and can render protein sequences with amino acids colored by property (polarity family).
- **Nucleotide composition** — the percentage of A, C, G, and T in the sequence, tabulated with Pandas and plotted with Seaborn.
- **GC-content** — calculated with Biopython's `SeqUtils.GC`. GC-content is used in PCR work to estimate primer annealing/melting temperature: higher GC means a more stable duplex.
- **Tri-nucleotide (trimer) composition** — counts for a defined set of 3-mers (k-mers), with normalized frequencies, tabulated and plotted. K-mer composition is a standard feature in sequence assembly, species identification, and related genomics tasks.

## Results on the COVID-19 genome

From the dataset in [dataset.md](dataset.md):

- Total nucleotides: **29,845**
- Nucleotide composition: A 29.82%, C 18.36%, G 19.60%, T 32.13%
- GC-content: **37.97%**
- Most frequent trimers in the counted set: AAT (760), ACA (754), ATG (722), TAA (717), CAA (702)

![Color-coded COVID-19 genome](https://github.com/IDrDomino/DNA-Sequence-Analysis-/assets/154571800/347fe3ba-139c-47f8-8c91-84fb3c4a805f)

![Nucleotide composition bar plot](https://github.com/IDrDomino/DNA-Sequence-Analysis-/assets/154571800/4fbf6b13-378c-461b-8934-3a2d99625905)

![Trinucleotide counts](https://github.com/IDrDomino/DNA-Sequence-Analysis-/assets/154571800/db5ff49b-684c-4c00-b857-9eecea7274fa)

![Trinucleotide bar plot](https://github.com/IDrDomino/DNA-Sequence-Analysis/assets/154571800/d41f2aff-334f-48d7-bf9f-13428eb6ad86)

## Dataset

The COVID-19 genome sequence dataset on Kaggle — download link in [dataset.md](dataset.md).

## Installation

```bash
git clone https://github.com/IDrDomino/DNA-Sequence-Analysis.git
cd DNA-Sequence-Analysis
pip install -r requirements.txt
```

## Usage

```bash
python dna_sequence_analysis.py path/to/sequence.fasta
```

The input may be a FASTA file or a plain-text file containing only the sequence. The script prints a color-coded view of the first 300 bases, the total length, the nucleotide composition, the GC-content, and the trimer counts with normalized frequencies. Add `--plot` to also display the composition bar plots.

## Repository structure

- `dna_sequence_analysis.py` — the analysis as a runnable script (originally developed as a Kaggle notebook)
- `lib.py` — the shared import set from the original notebook (Biopython, nglview, plotting and data libraries)
- `dataset.md` — dataset source and download link
- `requirements.txt` — Python dependencies

## Author

Antonio Domino — M.S. Human Genetics and Genomics. More bioinformatics projects: [github.com/IDrDomino](https://github.com/IDrDomino)

## License

MIT — see [LICENSE](LICENSE).
