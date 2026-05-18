# OpTIR-Py

Translation Initiation Region (TIR) optimizer for *E. coli* protein expression — a Python reimplementation of the OpTIR tool from [Yin et al. (2014)](https://doi.org/10.1016/j.bbrc.2014.10.148).

[中文文档](README_CN.md)

## Overview

OpTIR-Py optimizes the mRNA secondary structure of the Translation Initiation Region (TIR) to enhance heterologous protein expression in *E. coli*. It enumerates synonymous codon combinations for positions 2–12 of the target protein, computes the minimum free energy (ΔG) for each candidate TIR, and ranks candidates by ΔG — less stable structures (higher ΔG) are easier for the ribosome to unwind, leading to higher expression levels.

**Key features:**

- 🧬 Two-phase codon enumeration: preferred codons first, rare codons as fallback
- ⚡ Parallel ΔG computation with `ProcessPoolExecutor` and early stopping
- 📊 GUI with RNA secondary structure visualization (circle plot with coloured bases)
- 🌐 Bilingual interface (English / 中文) switchable at runtime
- 💻 Both CLI and PySide6 GUI interfaces

## Installation

### Prerequisites

- Python ≥ 3.9
- [ViennaRNA](https://www.tbi.univie.ac.at/RNA/) (recommended, for accurate ΔG & structure output) or `seqfold` (fallback, ΔG only)

### Install from source

```bash
git clone https://github.com/your-org/optir-py.git
cd optir-py
pip install .
```

### With ViennaRNA (recommended)

```bash
conda install -c conda-forge viennarna
pip install .
```

### Development install

```bash
pip install -e ".[dev]"
```

## Quick Start

### CLI

```bash
# Basic usage
optir --aa MVRSSSRTPSDK --vector "pET-28a(+)" --threshold -6 --top 10

# With all options
optir \
  --aa MVRSSSRTPSDK \
  --vector "pET-28a(+)" \
  --threshold -3.0 \
  --top 50 \
  --allow-rare \
  --workers 4 \
  --output results.csv \
  --max-combinations 5000000 \
  --early-stop
```

### GUI

```bash
optir-gui
```

Or run directly:

```bash
python -m optir.gui.main_window
```

**GUI Features:**

1. Enter the first 12 amino acids and select a vector
2. Configure ΔG threshold and other parameters
3. Click **Start Computation** to run the optimization
4. Click any result row to see the RNA secondary structure on the right panel
5. Use the **Language** menu to switch between English and Chinese
6. Export results as CSV or FASTA

## Input

| Parameter | Description |
|---|---|
| **Protein sequence** | First 12 amino acids of the target protein (must start with M) |
| **Vector** | Expression vector (determines the 35 nt upstream sequence) |
| **ΔG threshold** | Only candidates with ΔG > threshold are kept (default: −3.0 kcal/mol) |
| **Allow rare codons** | If no candidates found with preferred codons, retry with rare codons |
| **Top N** | Maximum number of candidates to return (default: 50) |

## Supported Vectors

| Vector | Upstream (35 nt, RNA) |
|---|---|
| pET-28a(+) | `AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC` |
| pET-21a(+) | `AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC` |
| pET-22b(+) | `AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC` |
| pET-15b | `AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC` |
| pGEX-4T-1 | `AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC` |
| pBAD/His | `AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC` |
| Custom | User-defined |

## Output

Each candidate includes:

- **Rank** — sorted by ΔG descending (least stable = best for expression)
- **ΔG (kcal/mol)** — minimum free energy of the 71 nt TIR
- **Rare codons** — whether rare codons were used
- **Rare positions** — which positions use rare codons
- **DNA sequence** — the full 71 nt TIR in DNA format
- **RNA sequence** — the full 71 nt TIR in RNA format

## How It Works

```
TIR region:  -35 ... -1 | +1 ... +36
             upstream 35nt | AUG + 33nt = 71 nt total

1. Enumerate synonymous codon combinations for positions 2–12
   (position 1 is fixed as AUG)
2. Combine each variant with the vector upstream to form a 71 nt TIR
3. Compute ΔG using ViennaRNA (or seqfold fallback)
4. Filter by ΔG threshold; rank candidates by ΔG descending
5. If no candidates found and rare codons allowed → re-run with all codons
```

## Algorithm Details

### Two-Phase Enumeration

1. **Phase 1 (Preferred codons only):** Uses the 46 preferred codons from Yin et al. Table 1. This limits the search space and avoids rare codons that may cause translational stalling.

2. **Phase 2 (Rare codons, if needed):** If Phase 1 yields no candidates above the ΔG threshold, a second pass enables rare codons at sensitive positions (default: positions 2–6, near the 5' end). As a last resort, all positions may use rare codons.

### Early Stopping

When `--early-stop` is enabled (default), enumeration stops after collecting `top_n × 5` candidates, avoiding unnecessary computation for large search spaces.

### Parallel Computation

ΔG calculations are distributed across multiple CPU cores using `ProcessPoolExecutor`. The LRU cache (200K entries) avoids recomputing ΔG for duplicate TIR sequences.

## Example: TNF-α Optimization

```python
from optir.engine import OpTIRParams, run_optir

params = OpTIRParams(
    aa_seq="MVRSSSRTPSDK",
    vector="pET-28a(+)",
    dg_threshold=-6.0,
    top_n=10,
)

results = run_optir(params)
for i, r in enumerate(results, 1):
    print(f"#{i}  ΔG = {r.delta_g:.2f}  {r.dna_sequence}")
```

## Testing

```bash
pip install -e ".[dev]"
pytest
```

## Citation

If you use OpTIR-Py in your research, please cite:

> Yin, J., Wang, J., Li, G., & Lin, G. (2014). An alternative method of enhancing the expression level of heterologous proteins in *Escherichia coli*. *Biochemical and Biophysical Research Communications*, 455(1–2), 198–204. https://doi.org/10.1016/j.bbrc.2014.10.148

## License

MIT License. See [LICENSE](LICENSE) for details.

## Disclaimer

⚠ This tool is for research purposes only. All predicted TIR sequences must be validated through wet-lab experiments before use in production.
