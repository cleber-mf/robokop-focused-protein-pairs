# Running focused ROBOKOP extraction on Longleaf

The focused extraction is CPU-only. It makes a small number of targeted
requests to the remote ROBOKOP service, then creates labels and split files.
Network/API response time matters more than CPU or GPU speed.

`scripts/submit_robokop_focused.sbatch` requests one CPU, 16 GB RAM, and up to
12 hours. It places `hov` first and falls back to `general`; remove `hov` from
the script if your account does not have permission to use it.

## 1. Place the project and output appropriately

Clone this project into your established Longleaf project location. By default,
the submission script reuses your prior ROBOKOP Conda environment and writes
focused data to its own subdirectory, so it cannot mix with the full-graph run.

```bash
cd /users/c/l/cleber/robokop_focused_protein_pairs
# Default run directory:
# /users/c/l/cleber/robokop_focused_protein_pairs/focused_pairs
```

Do not use your home directory for the extraction output.

## 2. Create the environment once

```bash
bash scripts/create_conda_env.sh
```

The project has no GPU, CUDA, or new Python-package dependencies. It reuses
your established environment at
`/nas/longleaf/home/cleber/conda-envs/robokop-proteome`. Set
`ROBO_CONDA_ENV=/another/path` before running either script only if you want a
different environment.

## 3. Submit and monitor

```bash
sbatch scripts/submit_robokop_focused.sbatch

squeue -u "$USER"
```

The job is restartable at the relationship-query level. If it is requeued or
interrupted, submit the same command again. Do not change the predicate policy
or `--include-edge-properties` when reusing the same run directory; use a new
directory, or intentionally delete/reset the state first.

The default creates one verified-absent negative for each positive. To create
three negatives per positive without editing code:

```bash
ROBO_NEGATIVES_PER_POSITIVE=3 \
  sbatch scripts/submit_robokop_focused.sbatch
```

To retain every positive-edge property/provenance field:

```bash
ROBO_INCLUDE_EDGE_PROPERTIES=1 \
  sbatch scripts/submit_robokop_focused.sbatch
```

## 4. Check results

After completion, inspect the output audit before modelling:

```bash
python -m json.tool "${ROBO_RUN_DIR}/audit.json" | less
head -n 3 "${ROBO_RUN_DIR}/train.csv"
head -n 3 "${ROBO_RUN_DIR}/heldout.csv"
```

Use `heldout_positive_edges_to_remove_from_kg.csv` to remove held-out positive
edges before learning any KG/topological embedding. The model must not receive
those edges as graph input during training.

The default split holds out pairs, not proteins: nodes can appear in both files,
but no labelled pair appears in both. A protein-disjoint benchmark is a
separate, stricter experiment.
