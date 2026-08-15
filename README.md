# 🧬 DNA Sequence Analyzer

A Python toolkit for analyzing DNA sequences from FASTA files — available both as a command-line tool and an interactive web application.

## Features

- **FASTA parsing** — reads single or multi-sequence FASTA files
- **Sequence length** calculation
- **GC content** calculation
- **Reverse complement** generation
- **ORF (Open Reading Frame) detection** across all 6 reading frames, with protein translation
- **Motif search** — find all positions of a custom DNA motif (supports overlapping matches)
- **CSV export** of full analysis results
- **Web interface** built with Streamlit for interactive use without coding

## Tech Stack

- Python 3
- [Biopython](https://biopython.org/) — sequence parsing, translation, reverse complement
- [Streamlit](https://streamlit.io/) — web interface
- [Pandas](https://pandas.pydata.org/) — data handling and CSV export

## Project Structure

```
DNA_Analysis/
├── app.py              # Streamlit web application
├── DNA_Toolkit.py       # Core analysis functions
├── main.py              # Command-line interface
├── requirements.txt     # Python dependencies
└── sample_sequences.fasta  # Example input file
```

## Installation

```bash
git clone https://github.com/YOUR_USERNAME/DNA_Analysis.git
cd DNA_Analysis
pip install -r requirements.txt
```

## Usage

### Command line

```bash
python main.py
```

Reads `sample_sequences.fasta` and outputs a full analysis report to the terminal and to `dna_analysis_report.csv`.

### Web application

```bash
streamlit run app.py
```

Upload a FASTA file, set a custom search motif and minimum protein length, and view/download results interactively.

## Example Output

| Sequence ID | Length (bp) | GC Content (%) | Motif Positions | ORF Proteins |
|---|---|---|---|---|
| Sample_Gene_01 | 120 | 52.5 | [15, 42] | MAIVMGR... |

## About

Built as a learning/portfolio project combining a background in molecular biology and biotechnology with Python development. Part of an ongoing series of bioinformatics tools — see also my solutions to [Rosalind](https://rosalind.info/) problems in other repositories.

## License

MIT
