# nsP2 Peptide Prospecting

Target-oriented screening pipeline for translated small ORF-derived peptides as putative binders of the Chikungunya virus nsP2 protease domain (CHIKV nsP2pro).

## Overview

`prospect\\\_nsp2\\\_peptides.py` prioritizes translated peptide or smORF FASTA sequences using physicochemical descriptors, a CPP-like proxy score, a conservative hemolysis-risk heuristic, and a composite nsP2-oriented binding-compatibility score. The script also exports ranked FASTA files for downstream peptide-protein docking and can integrate post hoc docking/contact results.

## Main features

* Reads translated peptide/smORF FASTA files.
* Removes invalid amino acid characters and duplicate sequences.
* Filters peptides by length.
* Calculates physicochemical descriptors using Biopython ProtParam.
* Calculates hydrophobic moment and Boman-like index.
* Generates a CPP-like proxy score and hemolysis-risk heuristic.
* Computes a composite `nsP2\\\_Binding\\\_Score`.
* Classifies candidates as high, intermediate or low priority.
* Exports ranked XLSX, CSV, FASTA and summary files.

## Installation

```bash
conda create -n nsp2-peptides python=3.11 -y
conda activate nsp2-peptides
pip install -r requirements.txt
```

## Basic usage

```bash
python prospect\\\_nsp2\\\_peptides.py input\\\_peptides.faa
```

## Recommended usage

```bash
python prospect\\\_nsp2\\\_peptides.py input\\\_peptides.faa \\\\
  --min\\\_len 8 \\\\
  --max\\\_len 35 \\\\
  --top\\\_n 50 \\\\
  --score\\\_cutoff 0.62
```

## Integrating docking results

The optional docking CSV must contain either `Peptide\\\_ID` or `Sequence` and may include:

```text
Docking\\\_score,Contact\\\_Cys478,Contact\\\_His548,Contact\\\_Asn547,Contact\\\_Trp549
```

Example:

```bash
python prospect\\\_nsp2\\\_peptides.py input\\\_peptides.faa \\\\
  --docking\\\_csv docking\\\_results.csv
```

## Output files

The script creates an output directory named `<input>\\\_nsp2\\\_analysis\\\_v1\\\_0` by default and writes:

* `<input>\\\_nsp2\\\_candidates.xlsx`
* `<input>\\\_nsp2\\\_candidates.csv`
* `<input>\\\_TOPN\\\_for\\\_docking.fasta`
* `<input>\\\_HIGH\\\_priority\\\_for\\\_docking.fasta`
* `<input>\\\_HIGH\\\_INTERMEDIATE\\\_for\\\_docking.fasta`
* `<input>\\\_RECOMMENDED\\\_for\\\_docking\\\_score<cutoff>.fasta`
* `summary.txt`

## Important note

This script prioritizes peptides and integrates docking results, but does not perform molecular docking. Docking should be performed with external tools such as HPEPDOCK, CABS-dock, HADDOCK, GalaxyPepDock or Rosetta FlexPepDock.

## Citation

If you use this software, please cite the Zenodo DOI associated with the released version and the related manuscript.

## License

MIT License.

