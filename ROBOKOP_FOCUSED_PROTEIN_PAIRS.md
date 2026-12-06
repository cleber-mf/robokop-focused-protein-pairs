# Focused ROBOKOP protein--drug and protein--disease dataset

Use `robokop_extract_protein_drug_disease.py` when the task is limited to
protein-centred drug and disease pairs. It is much faster than the previous
all-neighbourhood extractor because it queries only a small, explicit set of
ROBOKOP relationship types. It does not download every edge around every
protein.

## What the default extraction means

| Pair type | Kept Biolink predicates | Deliberately excluded |
| --- | --- | --- |
| Protein--drug | `directly_physically_interacts_with`, `physically_interacts_with`, `target_for` | `related_to`, `associated_with`, `affects`, literature co-occurrence, and all unlisted predicates |
| Protein--disease | `causes`, `contributes_to`, `disease_has_basis_in`, `predisposes_to_condition` | `gene_associated_with_condition`, `related_to`, `associated_with`, `affects`, and all unlisted predicates |

There is an unavoidable semantic distinction: a protein can physically or
molecularly interact with a drug, but it does not physically interact with a
disease. The disease policy therefore keeps specific causal/etiologic links.
If the project requires *only physical interactions*, use protein--drug pairs
only; the protein--disease portion should not be called an interaction set.

The policy intentionally does **not** use broad Biolink predicates such as
`related_to`, `associated_with`, or `affects`.

## Run it

```bash
python3 /Users/cleber/Library/CloudStorage/Dropbox/Mac/Documents/Codex/2026-12-03/i-x20/outputs/robokop_extract_protein_drug_disease.py \
  --out-dir /Users/cleber/Library/CloudStorage/Dropbox/Mac/Documents/Codex/2026-12-03/i-x20/outputs/robokop_focused_pairs
```

The defaults create a 80% train / 20% held-out split and one verified-absent
negative for each positive. The extraction is restartable: rerun the same
command after an interruption. To intentionally start the same folder again,
add `--reset-state`.

For a 1:3 positive:negative dataset:

```bash
python3 /Users/cleber/Library/CloudStorage/Dropbox/Mac/Documents/Codex/2026-12-03/i-x20/outputs/robokop_extract_protein_drug_disease.py \
  --out-dir /Users/cleber/Library/CloudStorage/Dropbox/Mac/Documents/Codex/2026-12-03/i-x20/outputs/robokop_focused_pairs \
  --negatives-per-positive 3
```

Only add the less-specific interaction predicate if the scientific protocol
explicitly permits it:

```bash
--drug-predicates biolink:directly_physically_interacts_with,biolink:physically_interacts_with,biolink:target_for,biolink:interacts_with
```

## Outputs

| File | Purpose |
| --- | --- |
| `train.csv` | Labeled pairs used for model fitting. |
| `heldout.csv` | Labeled pairs reserved for final evaluation. Do not use it for feature selection or parameter tuning. |
| `examples.csv` | Train and held-out pairs together, with labels and split. |
| `positive_edges.csv` | One row per qualifying ROBOKOP edge. Add `--include-edge-properties` when complete source/provenance properties are needed. |
| `heldout_positive_edges_to_remove_from_kg.csv` | Exact held-out positive edge IDs. Remove these from any graph used to learn topological/KG embeddings. |
| `audit.json` | Predicate policy, graph metadata, counts, seed, label semantics, and leakage check. |

`label = 1` means the pair has at least one allowed predicate in the captured
ROBOKOP graph. `label = 0` means the script queried the pair against **all**
ROBOKOP predicates and found no edge. It does not prove that the pair has no
biological relationship in the real world; it means no link was present in this
ROBOKOP snapshot.

## Split and leakage rule

The default is a **pair-level edge split**. A protein or drug/disease can occur
in both splits, but the same `(protein, partner, pair type)` can never occur in
both. This is appropriate for the usual transductive link-prediction question:
“Can the model recover an unseen link between known nodes?”

Before creating a topology/KG embedding, remove every edge listed in
`heldout_positive_edges_to_remove_from_kg.csv` from the graph. Otherwise the
embedding has already seen the relationship it is asked to predict.

For a harder new-protein evaluation, make a separate protein-disjoint split;
do not describe it as the same benchmark because it tests a different question.
