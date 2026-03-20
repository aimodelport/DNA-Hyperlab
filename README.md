# DNA Analysis Platform

An advanced Python-based DNA analysis project with a built-in 3D helix renderer.

This project started as a CLI DNA checker and was expanded into a multi-layer bioinformatics workflow:
- sequence validation and cleaning
- codon/start-stop analysis
- six-frame translation
- ORF discovery
- motif and restriction-site scanning
- repeat and complexity analysis
- protein physicochemical metrics
- 3D DNA helix visualization with labeled base pairs

---

## Features

### Core Sequence Analysis
- DNA validation (`A/T/C/G`)
- GC content calculation
- codon splitting
- start/stop codon localization
- reverse-complement generation
- mutation comparison (two-sequence mode)

### Advanced Bioinformatics
- six-frame translation (`+1,+2,+3,-1,-2,-3`)
- ORF detection with configurable minimum amino-acid length
- codon usage profiling
- k-mer frequency analysis (`k=2,3,6`)
- nucleotide composition percentages
- Shannon entropy (sequence complexity)
- motif scanning:
  - TATA-like motif
  - Kozak-like context
  - PolyA-like signal
  - CpG dinucleotide
- restriction site scanning:
  - EcoRI, BamHI, HindIII, NotI, XhoI
- tandem repeat detection
- protein property analysis:
  - molecular weight
  - aromaticity
  - instability index
  - isoelectric point (pI)
  - GRAVY hydropathy
  - extinction coefficients

### 3D DNA Model
- double-helix geometry with biologically inspired parameters
- colored base points by nucleotide identity
- strand backbones and bond connectors
- base-pair labels (`index:base-complement`)
- output image export (`dna_helix.png`)

---

## Tech Stack

- Python 3
- [Biopython](https://biopython.org/)
- Matplotlib

---

## Project Structure

```text
DNAAnalysis/
├── dna_analyzer.py      # Main CLI app
├── dna_3d_model.py      # 3D helix visualization module
├── requirements.txt     # Python dependencies
├── dna_helix.png        # Example generated model output
├── index.html           # Project showcase web page
└── styles.css           # Website styling
```

---

## Setup and Run

```bash
cd "/Users/casonmayo/Documents/DNAAnalysis"
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 dna_analyzer.py
```

---

## Example Test Sequence

Use this sequence for a full demo:

```text
ATGCGTACGTTAGGATCCGCCACCATGGGCGGCGGCTATAAAGCGCGCGAAATTCCGGAATTCAAGCTTGCGGCCGCTCGAGATGAAACCCGGGTTTAAACGCGCGCGCGTATATATATATATAG
```

---

## Website View (Project Presentation)

Open the local website:

```bash
open index.html
```

This page summarizes:
- concept and motivation
- architecture
- feature set
- setup instructions
- sample output
- visual model section

---

## Publish Online (GitHub Pages)

1. Create a new public GitHub repo and upload this project.
2. Go to repo Settings -> Pages.
3. Set source to `Deploy from a branch`.
4. Select branch `main` and folder `/ (root)`.
5. Save, then wait about 1 minute.

Your live site URL will look like:

`https://<username>.github.io/<repo-name>/`

Detailed publish instructions are in `DEPLOY_LINKEDIN.md`.

---

## Notes

- The tool is educational/research-oriented and does not replace production genomics pipelines.
- Results depend on the input sequence and chosen thresholds (for ORF/repeat detection).

