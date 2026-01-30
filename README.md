# primer_probe_design

Design and filter qPCR primer+probe (TaqMan) sets against inclusivity (S1) and exclusivity (S2) sequence sets.

## Installation

```bash
pip install -r requirements.txt
```

## Usage

```bash
python primer_probe_design.py \
    --s1 S1.fasta \
    --s2 S2.fasta \
    --output results.xlsx
```

### Key parameters

| Flag | Default | Description |
|------|---------|-------------|
| `--s1` | *(required)* | FASTA file with target sequences (inclusivity) |
| `--s2` | *(required)* | FASTA file with non-target sequences (exclusivity) |
| `--output` / `-o` | *(required)* | Output Excel (.xlsx) path |
| `--s1-threshold` | 0.95 | Min identity (0–1) each oligo must have to **every** S1 sequence |
| `--s2-threshold` | 0.90 | Max identity (0–1); sets with identity ≥ this to **any** S2 sequence are rejected |
| `--s2-window` | 200 | Sliding-window size (bp) used when scanning S2 sequences |
| `--num-return` | 50 | Number of candidate sets primer3 generates |
| `--mv-conc` | 50.0 | Monovalent cation concentration (mM) for Tm calculation |
| `--dv-conc` | 1.5 | Divalent cation concentration (mM) |
| `--dntp-conc` | 0.2 | dNTP concentration (mM) |
| `--dna-conc` | 250.0 | Oligo concentration (nM) |

Run `python primer_probe_design.py --help` for the full list of primer3 design parameters.

### Output columns

| Column | Meaning |
|--------|---------|
| `primer_fwd_seq` / `primer_rev_seq` / `probe_seq` | Oligo sequences |
| `Tm_fwd` / `Tm_rev` / `Tm_probe` | Melting temperatures (°C) |
| `min_id_S1_fwd` / `_rev` / `_probe` | Minimum % identity across all S1 sequences |
| `max_id_S2_fwd` / `_rev` / `_probe` | Maximum % identity across all S2 sequences |
| `amplicon_size` | Amplicon length (bp) |
| `penalty` | Primer3 pair penalty score |
