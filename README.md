# SnapFISH-M

**SnapFISH-M** identifies multi-way chromatin interactions (triplets) from single-cell multiplexed DNA FISH data. 

---

## Requirements

- Python >= 3.8
- numpy
- pandas
- scipy
- statsmodels
- scikit-learn

Install all dependencies:

```bash
pip install -r requirements.txt
```

---

## Installation

```bash
git clone https://github.com/Dolce-99/SnapFISH-M.git
cd SnapFISH-M
pip install -r requirements.txt
```

---

## Input Files

### Coordinate file (`--coordir`)

Tab-separated file with one row per locus per cell. Required columns:

| Column | Description |
|--------|-------------|
| `chr` | Chromosome |
| `cell_id` | Unique cell identifier |
| `pos` | Locus index (must match `pos` in annotation file) |
| `x` | X coordinate |
| `y` | Y coordinate |
| `z` | Z coordinate |

### Annotation file (`--anndir`)

Tab-separated file with one row per genomic locus. Required columns:

| Column | Description |
|--------|-------------|
| `chr` | Chromosome |
| `start` | Genomic start position (bp) |
| `end` | Genomic end position (bp) |
| `pos` | Locus index |

See `example/` for file format examples.

---

## Usage

```bash
python SnapFISH-M.py \
    --coordir <coordinate_file> \
    --anndir  <annotation_file> \
    --outdir  <output_directory> \
    --dataname <prefix> \
    --cores   <num_cores>
```

### Arguments

| Argument | Required | Description |
|----------|----------|-------------|
| `--coordir` | Yes | Path to 3D coordinate file |
| `--anndir` | Yes | Path to annotation file |
| `--outdir` | Yes | Path to output directory (created if it does not exist) |
| `--dataname` | Yes | Prefix for all output file names |
| `--cores` | Yes | Number of CPU cores for parallel triplet processing |
| `--cutoff` | No | Fixed Euclidean distance threshold (default: auto-calculated from adjacent loci) |
| `--writeout` | No | Write intermediate 3D distance and local background matrices |
| `--call_summit` | No | Call summit triplets by clustering significant triplets (Step 4) |

---

## Example

```bash
python SnapFISH-M.py \
    --coordir  example/example_coor.txt \
    --anndir   example/example_ann.txt \
    --outdir   example_output \
    --dataname example \
    --cores    4 \
```

---

## Output Files

Output files are written to `--outdir`, with one file per chromosome named `{dataname}chr{chr}`.

### `output_proportion_{dataname}chr{chr}.txt`

Contains all triplets passing the minimum coverage filter.

| Column | Description |
|--------|-------------|
| `combination` | Triplet of locus indices `(a, b, c)` |
| `contact_frequency` | Triplet contact frequency |
| `z-score` | Z-score of proportion within same-gap group |
| `p-value` | One-tailed p-value |
| `q-value` | BH FDR-adjusted q-value |

### `output_triplet_summit_{dataname}chr{chr}.txt`

Produced by Step 4 (`--call_summit`). One representative triplet per cluster.

Contains the same columns as the proportion file, plus:

| Column | Description |
|--------|-------------|
| `ClusterSize` | Number of significant triplets in the cluster |

---

## License

MIT — see [LICENSE](LICENSE).
