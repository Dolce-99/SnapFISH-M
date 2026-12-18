# SnapFISH-M

**SnapFISH-M** identifies three-way chromatin contacts from multiplexed DNA FISH data (for example ORCA or DNA seqFISH+).
A three-way contact is a triplet of imaged genomic segments that are close to each other in the same chromosome copy more often than expected for their 1D genomic distances.

For every triplet of segments, SnapFISH-M computes two statistics from the same chromosome copies:

- **Local enrichment**: the probability that all three segment pairs are closer than their local background.
- **Event rate**: the proportion of copies in which all three pairwise distances are below 200 nm and below their local background.

Both are normalized among triplets with the same 1D distances, combined into one test with FDR control, and the significant triplets (candidates) are reduced to summits.

---

## Requirements

- Python >= 3.8
- numpy, pandas, scipy

```bash
git clone https://github.com/Dolce-99/SnapFISH-M.git
cd SnapFISH-M
pip install -r requirements.txt
```

---

## Quick start

```bash
bash example/run_example.sh
```

This runs SnapFISH-M on the example data and compares the result with `example/expected/`. It takes well under a minute and about 0.5 GB of memory. The last lines of the output should be:

```
candidates: 458 (expected 458) -> identical
summits: 122 (expected 122) -> identical
known HoxA contact 23-46-57: candidate, FDR = 1.2e-06; nearest summit 23-46-58 (1 segment away)
PASS
```

The example data are a small subset for testing the software, not a full dataset: 2,000 randomly selected chromosome copies of the *HoxA* locus (chr6:50,500,001-52,780,076, mm10; 76 segments of 30 kb) from the ORCA data of untreated CTCF-AID mouse embryonic stem cells of Hafner et al. (*Mol. Cell* 2023; 4DN data portal), with coordinates rounded to 0.1 nm. Segments 23, 46 and 57 are the three-way contact reported in that study.

The command inside the script is:

```bash
python SnapFISH-M.py \
    --coordir  example/example_coor.txt.gz \
    --anndir   example/example_ann.txt \
    --outdir   example_output \
    --dataname example \
    --step     30000
```

`--step` is the resolution of the data in bp (here 30-kb segments).

---

## Input files

Both files are tab-separated with a header line and can be gzip-compressed.

### Coordinate file (`--coordir`)

One row per detected segment per chromosome copy.

| Column | Description |
|--------|-------------|
| `chr` | Chromosome (or any label of the imaged region) |
| `cell_id` | Identifier of the chromosome copy |
| `pos` | Segment identifier (must match `pos` in the annotation file) |
| `x`, `y`, `z` | 3D coordinates **in nm** |

- A chromosome copy is one traced copy of the imaged region, i.e. one allele in one cell. If both alleles of a cell were traced, give them different `cell_id` values.
- Segments that were not detected in a copy are simply absent (or have empty coordinates).

### Annotation file (`--anndir`)

One row per imaged segment.

| Column | Description |
|--------|-------------|
| `chr` | Chromosome (same labels as in the coordinate file) |
| `start` | Genomic start position (bp) |
| `end` | Genomic end position (bp) |
| `pos` | Segment identifier |

- Each value of `chr` is analyzed separately, and its segments are treated as one imaged region. If several separate regions were imaged on one chromosome, give each region its own label in the `chr` column of both files.
- Segments should have one common size, the resolution of the data (for example 25 kb or 30 kb; see `--step`). SnapFISH-M places the segments on a grid of this size that starts at the first segment, and the position on this grid is the index used for all distances. A bin of the grid without a row in the annotation (not imaged) keeps its place as a segment without data, and the following segments are not shifted. Such bins can therefore be left out of the annotation or listed without coordinates; the result is the same.

---

## Usage

```bash
python SnapFISH-M.py \
    --coordir  <coordinate_file> \
    --anndir   <annotation_file> \
    --outdir   <output_directory> \
    --dataname <prefix>
```

| Argument | Required | Description |
|----------|----------|-------------|
| `--coordir` | Yes | 3D coordinate file |
| `--anndir` | Yes | Annotation file |
| `--outdir` | Yes | Output directory (created if it does not exist) |
| `--dataname` | Yes | Prefix of the output files |
| `--dist` | No | Euclidean distance threshold of the co-proximity event, in nm (default: 200) |
| `--fdr` | No | FDR threshold of triplet candidates (default: 0.1) |
| `--singleton_fdr` | No | FDR threshold of isolated candidates reported as summits (default: 0.05) |
| `--step` | Recommended | Resolution of the data in bp: the genomic distance between adjacent targeted segments, e.g. `25000` for 25-kb data (default: median distance between consecutive segments of each chromosome) |
| `--cores` | No | Number of chromosomes processed in parallel (default: 1) |
| `--write_all` | No | Also write the statistics of all testable triplets |

---

## Output files

All files are tab-separated and written to `--outdir`.

| File | Content |
|------|---------|
| `<dataname>.summits.txt` | The three-way contacts (summits). This is the main result. |
| `<dataname>.candidates.txt` | All triplet candidates, with their cluster and a flag for summits |
| `<dataname>.summary.txt` | One row per chromosome: segments, bins without a segment, copies, resolution, testable triplets, candidates, summits |
| `<dataname>.triplets.txt.gz` | All testable triplets with their statistics (only with `--write_all`) |

Columns of the candidate and summit files:

| Column | Description |
|--------|-------------|
| `chr` | Chromosome |
| `a`, `b`, `c` | The three segments (anchors) of the triplet, as the `pos` identifiers of the annotation file, with a < b < c in genomic order |
| `a_start`, `a_end`, ... | Genomic coordinates of the three anchors |
| `n_copies` | Copies in which all three distances and local backgrounds are available |
| `local_enrichment` | Local-enrichment statistic |
| `event_rate` | Event rate = `n_event_copies` / `n_copies` |
| `n_event_copies` | Copies with all three distances below the threshold and below their local background |
| `prop_close` | Proportion of copies with all three distances below the threshold |
| `z1`, `z2` | Local-enrichment z-score and event-rate z-score |
| `z`, `p_value`, `FDR` | SnapFISH-M z-score, one-sided P-value and FDR |
| `cluster_id`, `cluster_size` | Cluster of neighboring candidates and its number of candidates |
| `is_summit` | Whether the candidate is a summit (candidate file only) |
| `summit_type` | `cluster` (summit of a cluster of two or more candidates) or `singleton` (isolated candidate) |

---

## Method

1. **Distances and local background.** For every pair of segments in every copy, the Euclidean distance is compared with its local background: the mean distance of the surrounding segment pairs (the 5 x 5 block of pairs around it without the central 3 x 3 block), as in SnapFISH. The block is defined on the grid of the resolution (`--step`): both segments within two bins of the pair, excluding the pairs with both segments within one bin. Bins without a segment count as missing.
2. **Testable triplets.** Triplets (a, b, c) whose consecutive anchors are at least three bins apart (b - a >= 3 and c - b >= 3, in bins of the resolution) and whose three distances and local backgrounds are available in at least 5% of the copies.
3. **Two statistics.** The local-enrichment statistic is the probability, under a trivariate Gaussian fitted to the three values of log(distance / local background) across copies, that all three pairs are closer than their local background. The event rate is the proportion of copies in which all three distances are below 200 nm and below their local background.
4. **Test.** Within each group of triplets with the same 1D distance pair (b - a, c - b), in bins, each statistic is converted to a z-score (mean and SD after removing the top 5%; groups of fewer than 10 triplets are not tested). The two z-scores are combined, (z1 + z2) / sqrt(2), normalized again in the same way, converted to a one-sided P-value and adjusted with the Benjamini-Hochberg procedure within the group.
5. **Candidates.** A triplet is a candidate if (1) FDR < 0.1; (2) the median distance of each of its three pairs is below twice the typical distance between adjacent segments; (3) all three distances are below 200 nm in more than 2% of the copies; and (4) the event is observed in at least 5 copies.
6. **Summits.** Candidates within one bin of each other at all three anchors are neighbors, and connected candidates form a cluster. In a cluster of two or more candidates, the candidate with the lowest FDR is a summit; candidates within two bins of it at all three anchors are removed, and the step is repeated on the rest of the cluster. An isolated candidate (singleton) is reported as a summit only if its FDR is below 0.05.

---

## Practical notes

- **Units.** Coordinates must be in nm, because the method uses a 200-nm threshold. SnapFISH-M prints a warning when the distance between adjacent segments looks implausible for nm.
- **Number of copies and detection efficiency.** In our tests the calls were stable with about 1,000 chromosome copies or more. When both segments of adjacent pairs are detected in fewer than about 30% of the copies, the local background cannot be computed and no triplet is testable.
- **Resolution (`--step`).** Set `--step` to the resolution of your data (the genomic distance between adjacent targeted segments). All distances of the method are counted in bins of this size: the distance between anchors, the 1D distance pair of a triplet, the local neighborhood of a segment pair and the neighbors of a candidate. Without `--step`, SnapFISH-M uses the median distance between consecutive segments of each chromosome and prints a message when the segments are not evenly spaced. When some bins between the first and the last segment have no segment, SnapFISH-M reports their number and treats them as missing data.
- **Time and memory.** Memory grows with (number of segment pairs) x (number of copies). The example (76 segments, 2,000 copies) takes about 10 seconds and 0.5 GB; a locus of 96 segments with 8,000 copies takes about 1.5 minutes and 1.7 GB.

---

## Citation

A manuscript describing SnapFISH-M is in preparation.

---

## License

MIT — see [LICENSE](LICENSE).
