# Focused ROBOKOP protein-pair extraction

This project creates a small, model-ready ROBOKOP dataset for two pair types:

- gene/protein ↔ drug;
- gene/protein ↔ disease.

Unlike the previous all-neighbourhood exporter, it queries only a strict,
explicit Biolink predicate allowlist. It then creates reproducible training and
held-out CSVs with conservative binary labels.

Repository: <https://github.com/cleber-mf/robokop-focused-protein-pairs>

## Project layout

```text
.
├── robokop_extract_protein_drug_disease.py  # focused extractor
├── environment.yml                           # minimal Longleaf Conda environment
├── ROBOKOP_FOCUSED_PROTEIN_PAIRS.md          # data policy and local usage
├── LONGLEAF.md                                # cluster setup, submission, monitoring
└── scripts/
    ├── create_conda_env.sh
    └── submit_robokop_focused.sbatch
```

By default on Longleaf, data, SQLite state, and temporary files are written to
`/users/c/l/cleber/robokop_focused_protein_pairs/focused_pairs`, separately
from the source code. Set `ROBO_RUN_DIR` when submitting to override it.

## Default data policy

| Pair type | Retained Biolink predicates |
| --- | --- |
| Protein--drug | `directly_physically_interacts_with`, `physically_interacts_with`, `target_for` |
| Protein--disease | `causes`, `contributes_to`, `disease_has_basis_in`, `predisposes_to_condition` |

Broad predicates—including `related_to`, `associated_with`, and `affects`—are
excluded. Protein--disease records are specific causal/etiologic links, not
physical interactions.

The script creates these labels:

- `1`: an allowed predicate joins the pair in the ROBOKOP snapshot.
- `0`: no ROBOKOP edge of any predicate joins the pair in that snapshot.

The second rule prevents a pair linked only by a broad, excluded predicate from
being mislabeled as negative. A zero still means “absent from this ROBOKOP
snapshot,” not “biologically impossible.”

## Run locally

The program uses only the Python standard library:

```bash
python3 robokop_extract_protein_drug_disease.py \
  --out-dir /path/to/robokop_focused_pairs
```

For Longleaf instructions, environment creation, and job monitoring, see
[LONGLEAF.md](LONGLEAF.md).

## Outputs

| File | Purpose |
| --- | --- |
| `train.csv` | Labeled pairs used only for model fitting. |
| `heldout.csv` | Labeled pairs reserved for final evaluation. |
| `examples.csv` | All examples and their assigned split. |
| `positive_edges.csv` | The ROBOKOP edges supporting positive labels. |
| `heldout_positive_edges_to_remove_from_kg.csv` | Exact held-out positive edges to remove before learning KG/topological embeddings. |
| `audit.json` | Capture date, predicate policy, split seed, label semantics, and counts. |

The split is pair-disjoint: the same `(protein, partner, pair type)` cannot be
in both train and held-out files. This is a standard transductive link-prediction
split, so individual proteins and partners can occur in both files.
