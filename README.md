### Bioinformatics course
- **Professor**: [Paul A. Gagniuc](https://github.com/Gagniuc)
- **Faculty**: [Faculty of Engineering in Foreign Languages ​​(FILS)](https://fils.upb.ro/en/home-english-2/)
- **University**: [UPB](https://upb.ro/)
- Student: BUDU Octavian-Andrei

Two Python programs:

- **`restriction_digest.py`** – digests a DNA sequence with restriction enzymes (EcoRI, BamHI, HindIII, TaqI, HaeIII or your own), alone and in combinations. It reports the number of cleavages, the cleavage positions and the fragment lengths, and simulates an agarose electrophoresis gel.
- **`transposons.py`** – generates a random DNA sequence and inserts transposons (inverted repeats at least 10 bp apart): one after the other, nested and overlapping. It then searches the sequence for inverted repeats and reports the position and length of each transposon.

## Requirements

Python 3 with `numpy` and `matplotlib` (`tkinter` for the GUI).

```bash
pip install numpy matplotlib
```

## Usage

### Restriction digest

Open the GUI:

```bash
python3 restriction_digest.py
```

Command line, from a FASTA file or an NCBI accession:

```bash
python3 restriction_digest.py --fasta genome.fna --gel gel.png
python3 restriction_digest.py --accession NC_001416 -e EcoRI BamHI HindIII TaqI HaeIII --gel gel.png
```

| Option | Description |
|---|---|
| `-e`, `--enzymes` | enzymes to use (default: EcoRI BamHI HindIII) |
| `--custom NAME=SITE` | add an enzyme, cut marked with `^`, e.g. `EcoRV=GAT^ATC` |
| `--combine` | `all` (default), `pairs`, `together` or `none` |
| `--circular` | treat the DNA as circular |
| `--gel FILE` | save the simulated gel image |
| `--max-rows N` | limit the positions/fragments listed per lane |

### Transposons

```bash
python3 transposons.py
python3 transposons.py --seed 7 --length 5000 --plot map.png --fasta seq.fasta
```

| Option | Description |
|---|---|
| `--length` | length of the random sequence (default: 3000) |
| `--seed` | random seed (default: 1) |
| `--ir MIN MAX` | inverted repeat length range (default: 15 25) |
| `--min-gap` | minimum distance between the two inverted repeats (default: 10) |
| `--plot FILE` | save a map of the transposons |
| `--fasta FILE` | save the generated sequence |
