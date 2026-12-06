#!/usr/bin/env python3
"""Extract a focused ROBOKOP protein--drug / protein--disease link dataset.

This deliberately does *not* download a protein's entire ROBOKOP
neighbourhood.  It asks the graph only for a short, explicit list of
relationship types, then creates reproducible binary train and held-out CSVs.

Label meaning
-------------
  1: the pair has at least one predicate in the selected relation policy.
  0: the pair has no ROBOKOP edge of *any* predicate at the graph snapshot.

The second rule is intentionally conservative: a pair linked only by an
excluded broad predicate such as ``biolink:related_to`` is not called a
negative.  It is excluded from negative sampling instead.

The default policy retains only specific links:
  protein--drug: direct physical interaction, physical interaction, target_for
  protein--disease: causes, contributes_to, disease_has_basis_in,
                     predisposes_to_condition

It excludes ``related_to``, ``associated_with``, ``affects``, text-mined
co-occurrence, ontology edges, and every other unlisted predicate.  Disease
links are causal/etiologic links, not physical interactions; ROBOKOP does not
semantically model a protein physically interacting with a disease.

Uses only the Python standard library.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import random
import sqlite3
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable, Iterator


ENDPOINT = "https://robokop-automat.apps.renci.org/robokopkg/cypher"
METADATA_ENDPOINT = "https://robokop-automat.apps.renci.org/robokopkg/metadata"

# The deployed graph includes full Biolink ancestor labels.  The first two
# labels capture Gene, Protein, and Gene&Protein nodes; the latter two retain
# compatibility with graphs that expose only the union category.
PROTEIN_LABELS = (
    "biolink:Gene",
    "biolink:Protein",
    "biolink:GeneOrGeneProduct",
    "biolink:GeneOrProtein",
)

# ``interacts_with`` is intentionally not included: it is less specific than
# physical/direct physical interaction.  Add it explicitly only if wanted.
DEFAULT_DRUG_PREDICATES = (
    "biolink:directly_physically_interacts_with",
    "biolink:physically_interacts_with",
    "biolink:target_for",
)

# These are specific etiologic/causal links. ``gene_associated_with_condition``
# and ``associated_with`` are deliberately not included because they are broad
# association predicates rather than a mechanistic claim.
DEFAULT_DISEASE_PREDICATES = (
    "biolink:causes",
    "biolink:contributes_to",
    "biolink:disease_has_basis_in",
    "biolink:predisposes_to_condition",
)

RAW_FIELDS = [
    "edge_id", "pair_id", "pair_type", "protein_id", "protein_name",
    "protein_categories", "partner_id", "partner_name", "partner_categories",
    "predicate", "subject_id", "object_id", "edge_properties", "split",
]
EXAMPLE_FIELDS = [
    "pair_id", "pair_type", "protein_id", "protein_name", "protein_categories",
    "partner_id", "partner_name", "partner_categories", "label",
    "positive_predicates", "evidence_edge_count", "edge_ids", "split",
]


def json_cell(value: Any) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def cypher_string(value: str) -> str:
    return json.dumps(value)


def leaf(value: str) -> str:
    return value.rsplit(":", 1)[-1]


def normalize_categories(value: Any) -> list[str]:
    if isinstance(value, str):
        try:
            value = json.loads(value)
        except json.JSONDecodeError:
            value = [value]
    if not isinstance(value, list):
        return []
    return sorted({str(item) for item in value})


def stable_hash(seed: int, value: str) -> str:
    return hashlib.sha256(f"{seed}|{value}".encode("utf-8")).hexdigest()


def pair_id(pair_type: str, protein_id: str, partner_id: str) -> str:
    return "|".join((pair_type, protein_id, partner_id))


def post_cypher(query: str, timeout: int, retries: int) -> list[dict[str, Any]]:
    """Run a Cypher query and return records keyed by returned column name."""
    body = json.dumps({"query": query}).encode("utf-8")
    for attempt in range(retries + 1):
        request = urllib.request.Request(
            ENDPOINT,
            data=body,
            headers={"Accept": "application/json", "Content-Type": "application/json"},
            method="POST",
        )
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                payload = json.loads(response.read().decode("utf-8"))
            if payload.get("errors"):
                raise RuntimeError(f"ROBOKOP Cypher errors: {json.dumps(payload['errors'])}")
            results = payload.get("results", [])
            if not results:
                raise RuntimeError(f"Unexpected ROBOKOP response: {json.dumps(payload)[:800]}")
            columns = results[0]["columns"]
            return [dict(zip(columns, item["row"], strict=True)) for item in results[0].get("data", [])]
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, json.JSONDecodeError) as error:
            if attempt == retries:
                raise RuntimeError(f"ROBOKOP request failed after {attempt + 1} attempt(s): {error}") from error
            delay = min(30, 2 ** attempt)
            print(f"ROBOKOP request failed ({error}); retrying in {delay}s", file=sys.stderr)
            time.sleep(delay)
    raise AssertionError("unreachable")


def fetch_metadata(timeout: int) -> dict[str, Any]:
    request = urllib.request.Request(METADATA_ENDPOINT, headers={"Accept": "application/json"})
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            result = json.loads(response.read().decode("utf-8"))
        return result if isinstance(result, dict) else {"metadata": result}
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, json.JSONDecodeError) as error:
        return {"metadata_retrieval_error": str(error)}


def relationship_pattern(predicate: str) -> str:
    """Return a Cypher-safe relationship-type pattern.

    Starting from a concrete relationship type lets Neo4j avoid scanning every
    edge in ROBOKOP.  Predicate comes only from the local allowlist/options.
    """
    return "`" + predicate.replace("`", "``") + "`"


def label_filter(variable: str, labels: Iterable[str]) -> str:
    literals = ", ".join(cypher_string(label) for label in labels)
    return f"any(label IN labels({variable}) WHERE label IN [{literals}])"


def make_positive_query(pair_type: str, predicate: str, include_edge_properties: bool) -> str:
    partner_label = "biolink:Drug" if pair_type == "protein_drug" else "biolink:Disease"
    properties_column = "properties(edge) AS edge_properties" if include_edge_properties else "{} AS edge_properties"
    return f"""
MATCH (protein)-[edge:{relationship_pattern(predicate)}]-(partner)
WHERE {label_filter('protein', PROTEIN_LABELS)}
  AND {cypher_string(partner_label)} IN labels(partner)
RETURN
  elementId(edge) AS edge_id,
  protein.id AS protein_id,
  protein.name AS protein_name,
  labels(protein) AS protein_categories,
  partner.id AS partner_id,
  partner.name AS partner_name,
  labels(partner) AS partner_categories,
  type(edge) AS predicate,
  startNode(edge).id AS subject_id,
  endNode(edge).id AS object_id,
  {properties_column}
""".strip()


def make_absence_query(candidates: list[tuple[str, str]]) -> str:
    """Check candidate pairs against *all* ROBOKOP predicates.

    This is done only for proposed negatives and starts from small exact-ID
    sets. It is far cheaper than extracting the entire graph merely to identify
    negatives. Do not use ``UNWIND`` here: the deployed ROBOKOP query planner
    handles this set-based form substantially better.
    """
    proteins = ", ".join(cypher_string(protein) for protein in sorted({pair[0] for pair in candidates}))
    partners = ", ".join(cypher_string(partner) for partner in sorted({pair[1] for pair in candidates}))
    return f"""
MATCH (protein)-[edge]-(partner)
WHERE protein.id IN [{proteins}]
  AND partner.id IN [{partners}]
RETURN protein.id AS protein_id,
       partner.id AS partner_id,
       count(edge) AS existing_edge_count
""".strip()


class Store:
    """Small restartable store for direct filtered queries, not the full KG."""

    def __init__(self, path: Path, signature: str, reset: bool) -> None:
        if reset:
            for candidate in (path, Path(f"{path}-wal"), Path(f"{path}-shm")):
                if candidate.exists():
                    candidate.unlink()
        path.parent.mkdir(parents=True, exist_ok=True)
        self.connection = sqlite3.connect(path)
        self.connection.row_factory = sqlite3.Row
        self.connection.execute("PRAGMA journal_mode=WAL")
        self.connection.execute("PRAGMA synchronous=NORMAL")
        self.connection.executescript("""
            CREATE TABLE IF NOT EXISTS metadata (key TEXT PRIMARY KEY, value TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS progress (
                query_key TEXT PRIMARY KEY, next_offset INTEGER NOT NULL, finished INTEGER NOT NULL
            );
            CREATE TABLE IF NOT EXISTS edges (
                edge_id TEXT PRIMARY KEY, pair_type TEXT NOT NULL,
                protein_id TEXT NOT NULL, protein_name TEXT, protein_categories TEXT NOT NULL,
                partner_id TEXT NOT NULL, partner_name TEXT, partner_categories TEXT NOT NULL,
                predicate TEXT NOT NULL, subject_id TEXT, object_id TEXT, edge_properties TEXT NOT NULL
            );
            CREATE INDEX IF NOT EXISTS edges_pair ON edges(pair_type, protein_id, partner_id);
        """)
        prior = self.get_metadata("signature")
        if prior is not None and prior != signature:
            raise ValueError(
                "The state database belongs to a different extraction configuration. "
                "Use a new --out-dir or deliberately pass --reset-state."
            )
        self.set_metadata("signature", signature)
        self.connection.commit()

    def close(self) -> None:
        self.connection.close()

    def get_metadata(self, key: str) -> str | None:
        result = self.connection.execute("SELECT value FROM metadata WHERE key = ?", (key,)).fetchone()
        return None if result is None else str(result[0])

    def set_metadata(self, key: str, value: str) -> None:
        self.connection.execute(
            "INSERT INTO metadata(key, value) VALUES (?, ?) "
            "ON CONFLICT(key) DO UPDATE SET value = excluded.value",
            (key, value),
        )

    def progress(self, query_key: str) -> tuple[int, bool]:
        row = self.connection.execute(
            "SELECT next_offset, finished FROM progress WHERE query_key = ?", (query_key,)
        ).fetchone()
        return (0, False) if row is None else (int(row[0]), bool(row[1]))

    def insert_page(
        self, query_key: str, pair_type: str, rows: list[dict[str, Any]], next_offset: int, finished: bool
    ) -> None:
        values = [
            (
                str(row["edge_id"]), pair_type, str(row["protein_id"]), row.get("protein_name"),
                json_cell(normalize_categories(row.get("protein_categories"))), str(row["partner_id"]),
                row.get("partner_name"), json_cell(normalize_categories(row.get("partner_categories"))),
                str(row["predicate"]), row.get("subject_id"), row.get("object_id"),
                json_cell(row.get("edge_properties", {})),
            )
            for row in rows
            if row.get("protein_id") and row.get("partner_id")
        ]
        with self.connection:
            self.connection.executemany(
                """INSERT OR IGNORE INTO edges(
                    edge_id, pair_type, protein_id, protein_name, protein_categories,
                    partner_id, partner_name, partner_categories, predicate,
                    subject_id, object_id, edge_properties
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                values,
            )
            self.connection.execute(
                "INSERT INTO progress(query_key, next_offset, finished) VALUES (?, ?, ?) "
                "ON CONFLICT(query_key) DO UPDATE SET next_offset = excluded.next_offset, "
                "finished = excluded.finished",
                (query_key, next_offset, int(finished)),
            )


def iter_policy(args: argparse.Namespace) -> Iterator[tuple[str, str]]:
    for predicate in args.drug_predicates:
        yield "protein_drug", predicate
    for predicate in args.disease_predicates:
        yield "protein_disease", predicate


def download_positives(store: Store, args: argparse.Namespace) -> None:
    for pair_type, predicate in iter_policy(args):
        query_key = f"{pair_type}|{predicate}"
        _, finished = store.progress(query_key)
        if finished:
            print(f"Already complete: {query_key}", file=sys.stderr)
            continue
        # ROBOKOP can efficiently start from a concrete relationship type, but
        # sorting/paginating element IDs forces an expensive global sort. The
        # strict endpoint-filtered relation subsets are practical to retrieve
        # in one request, which is both faster and safer than unstable pages.
        print(f"Querying {query_key}...", file=sys.stderr)
        rows = post_cypher(
            make_positive_query(pair_type, predicate, args.include_edge_properties), args.timeout, args.retries
        )
        store.insert_page(query_key, pair_type, rows, next_offset=0, finished=True)


def load_positives(store: Store) -> tuple[list[dict[str, Any]], dict[str, dict[str, dict[str, Any]]]]:
    """Return aggregated positive pairs and endpoint metadata by pair type."""
    grouped: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for db_row in store.connection.execute("SELECT * FROM edges ORDER BY pair_type, protein_id, partner_id"):
        row = dict(db_row)
        grouped[(row["pair_type"], row["protein_id"], row["partner_id"])].append(row)

    endpoint_data: dict[str, dict[str, dict[str, Any]]] = defaultdict(dict)
    positives: list[dict[str, Any]] = []
    for (pair_type, protein_id, partner_id), rows in grouped.items():
        first = rows[0]
        protein = {
            "id": protein_id, "name": first["protein_name"],
            "categories": first["protein_categories"],
        }
        partner = {
            "id": partner_id, "name": first["partner_name"],
            "categories": first["partner_categories"],
        }
        endpoint_data[pair_type].setdefault("proteins", {})[protein_id] = protein
        endpoint_data[pair_type].setdefault("partners", {})[partner_id] = partner
        positives.append({
            "pair_id": pair_id(pair_type, protein_id, partner_id),
            "pair_type": pair_type,
            "protein_id": protein_id,
            "protein_name": first["protein_name"] or "",
            "protein_categories": first["protein_categories"],
            "partner_id": partner_id,
            "partner_name": first["partner_name"] or "",
            "partner_categories": first["partner_categories"],
            "label": 1,
            "positive_predicates": ";".join(sorted({row["predicate"] for row in rows})),
            "evidence_edge_count": len({row["edge_id"] for row in rows}),
            "edge_ids": ";".join(sorted({row["edge_id"] for row in rows})),
            "split": "",
        })
    return positives, endpoint_data


def assign_positive_splits(positives: list[dict[str, Any]], fraction: float, seed: int) -> None:
    """Stratified, deterministic pair-level split; every positive pair stays whole."""
    by_type: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in positives:
        by_type[row["pair_type"]].append(row)
    for pair_type, rows in by_type.items():
        if len(rows) < 2:
            raise ValueError(f"Need at least two positive {pair_type} pairs to make train and held-out sets.")
        rows.sort(key=lambda row: stable_hash(seed, row["pair_id"]))
        n_heldout = min(max(1, round(len(rows) * fraction)), len(rows) - 1)
        for index, row in enumerate(rows):
            row["split"] = "heldout" if index < n_heldout else "train"


def absence_status(candidates: list[tuple[str, str]], args: argparse.Namespace) -> set[tuple[str, str]]:
    """Return candidates that have no edge of any predicate in ROBOKOP."""
    absent: set[tuple[str, str]] = set()
    for start in range(0, len(candidates), args.absence_batch_size):
        batch = candidates[start : start + args.absence_batch_size]
        rows = post_cypher(make_absence_query(batch), args.timeout, args.retries)
        existing = {
            (str(row["protein_id"]), str(row["partner_id"]))
            for row in rows
            if int(row["existing_edge_count"]) > 0
        }
        # The set query can also return existing cross-combinations of the
        # selected protein and partner ID pools. Only candidate pairs matter.
        absent.update(set(batch).difference(existing))
    return absent


def sample_negatives(
    positives: list[dict[str, Any]], endpoint_data: dict[str, dict[str, dict[str, Any]]], args: argparse.Namespace
) -> list[dict[str, Any]]:
    """Create disjoint verified-absent negatives for each pair type and split."""
    rng = random.Random(args.seed)
    positive_pairs: dict[str, set[tuple[str, str]]] = defaultdict(set)
    for row in positives:
        positive_pairs[row["pair_type"]].add((row["protein_id"], row["partner_id"]))

    negatives: list[dict[str, Any]] = []
    used_negatives: dict[str, set[tuple[str, str]]] = defaultdict(set)
    for pair_type in ("protein_drug", "protein_disease"):
        typed_positives = [row for row in positives if row["pair_type"] == pair_type]
        if not typed_positives:
            continue
        proteins = list(endpoint_data[pair_type]["proteins"].values())
        partners = list(endpoint_data[pair_type]["partners"].values())
        max_candidates = len(proteins) * len(partners) - len(positive_pairs[pair_type])
        if max_candidates <= 0:
            raise ValueError(f"No non-positive candidate pairs are available for {pair_type}.")

        for split in ("train", "heldout"):
            n_needed = sum(row["split"] == split for row in typed_positives) * args.negatives_per_positive
            if n_needed == 0:
                continue
            if n_needed > max_candidates - len(used_negatives[pair_type]):
                raise ValueError(f"Requested {n_needed} {pair_type} negatives for {split}, but the candidate pool is too small.")

            accepted: set[tuple[str, str]] = set()
            attempted: set[tuple[str, str]] = set()
            # The candidate universe can be very large, so do not materialize
            # its Cartesian product. Bound random draws, however, so a tiny
            # or nearly saturated pool cannot spin forever after every unseen
            # pair has already been proposed.
            draw_limit = max(1_000, n_needed * 1_000)
            while len(accepted) < n_needed:
                proposals: list[tuple[str, str]] = []
                target_batch = max(args.absence_batch_size, min(args.absence_batch_size * 4, n_needed - len(accepted)))
                draws = 0
                while len(proposals) < target_batch and draws < draw_limit:
                    draws += 1
                    protein = rng.choice(proteins)["id"]
                    partner = rng.choice(partners)["id"]
                    candidate = (protein, partner)
                    if candidate in positive_pairs[pair_type] or candidate in used_negatives[pair_type] or candidate in attempted:
                        continue
                    attempted.add(candidate)
                    proposals.append(candidate)
                if not proposals:
                    raise RuntimeError(
                        f"Could not find enough verified-absent {pair_type} pairs; "
                        "lower --negatives-per-positive or use a broader endpoint pool."
                    )
                absent = absence_status(proposals, args)
                accepted.update(absent)
                if len(accepted) > n_needed:
                    ordered = sorted(accepted, key=lambda item: stable_hash(args.seed, f"{pair_type}|{split}|{item}"))
                    accepted = set(ordered[:n_needed])

            used_negatives[pair_type].update(accepted)
            protein_lookup = endpoint_data[pair_type]["proteins"]
            partner_lookup = endpoint_data[pair_type]["partners"]
            for protein_id, partner_id in sorted(accepted):
                protein, partner = protein_lookup[protein_id], partner_lookup[partner_id]
                negatives.append({
                    "pair_id": pair_id(pair_type, protein_id, partner_id),
                    "pair_type": pair_type,
                    "protein_id": protein_id,
                    "protein_name": protein["name"] or "",
                    "protein_categories": protein["categories"],
                    "partner_id": partner_id,
                    "partner_name": partner["name"] or "",
                    "partner_categories": partner["categories"],
                    "label": 0,
                    "positive_predicates": "",
                    "evidence_edge_count": 0,
                    "edge_ids": "",
                    "split": split,
                })
    return negatives


def raw_rows(store: Store, examples: list[dict[str, Any]]) -> Iterator[dict[str, Any]]:
    split_by_pair = {row["pair_id"]: row["split"] for row in examples if row["label"] == 1}
    for db_row in store.connection.execute("SELECT * FROM edges ORDER BY pair_type, protein_id, partner_id, edge_id"):
        row = dict(db_row)
        identifier = pair_id(row["pair_type"], row["protein_id"], row["partner_id"])
        yield {
            "edge_id": row["edge_id"], "pair_id": identifier, "pair_type": row["pair_type"],
            "protein_id": row["protein_id"], "protein_name": row["protein_name"] or "",
            "protein_categories": row["protein_categories"], "partner_id": row["partner_id"],
            "partner_name": row["partner_name"] or "", "partner_categories": row["partner_categories"],
            "predicate": row["predicate"], "subject_id": row["subject_id"] or "",
            "object_id": row["object_id"] or "", "edge_properties": row["edge_properties"],
            "split": split_by_pair[identifier],
        }


def write_csv(path: Path, fields: list[str], rows: Iterable[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def assert_disjoint(examples: list[dict[str, Any]]) -> dict[str, Any]:
    train = {row["pair_id"] for row in examples if row["split"] == "train"}
    heldout = {row["pair_id"] for row in examples if row["split"] == "heldout"}
    overlap = train.intersection(heldout)
    if overlap:
        raise AssertionError(f"Leakage: {len(overlap)} pair IDs appear in both splits.")
    labels = {(row["pair_id"], row["label"]) for row in examples}
    if len(labels) != len(examples):
        raise AssertionError("Duplicate labelled examples were generated.")
    return {
        "passed": True,
        "pair_level_overlap_count": 0,
        "note": "This is a transductive edge split: proteins and partners may occur in both splits, but no labelled pair does.",
    }


def parse_predicates(raw: str, default: tuple[str, ...], option_name: str) -> tuple[str, ...]:
    values = tuple(item.strip() for item in raw.split(",") if item.strip()) if raw else default
    invalid = [value for value in values if not value.startswith("biolink:")]
    if invalid:
        raise ValueError(f"{option_name} values must be full Biolink CURIEs: {', '.join(invalid)}")
    return values


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--state-db", type=Path, help="Default: .robokop_focused_state.sqlite3 in --out-dir.")
    parser.add_argument("--reset-state", action="store_true", help="Discard an existing focused-extraction state.")
    parser.add_argument("--heldout-fraction", type=float, default=0.20)
    parser.add_argument("--negatives-per-positive", type=int, default=1)
    parser.add_argument("--seed", type=int, default=20261204)
    parser.add_argument("--absence-batch-size", type=int, default=100, help="Candidate pairs checked per global-absence request.")
    parser.add_argument("--timeout", type=int, default=180)
    parser.add_argument("--retries", type=int, default=3)
    parser.add_argument(
        "--include-edge-properties", action="store_true",
        help="Retain complete source/provenance properties for every positive edge; slower and larger.",
    )
    parser.add_argument(
        "--drug-predicates", default=",".join(DEFAULT_DRUG_PREDICATES),
        help="Comma-separated allowlist. Default: direct physical, physical, target_for.",
    )
    parser.add_argument(
        "--disease-predicates", default=",".join(DEFAULT_DISEASE_PREDICATES),
        help="Comma-separated allowlist. Default: causes, contributes_to, disease_has_basis_in, predisposes_to_condition.",
    )
    args = parser.parse_args()
    if not 0 < args.heldout_fraction < 1:
        parser.error("--heldout-fraction must be between 0 and 1.")
    if args.negatives_per_positive < 1:
        parser.error("--negatives-per-positive must be at least 1.")
    if args.absence_batch_size < 1 or args.timeout < 1 or args.retries < 0:
        parser.error("absence batch size and timeout must be positive; retries cannot be negative.")
    try:
        args.drug_predicates = parse_predicates(args.drug_predicates, DEFAULT_DRUG_PREDICATES, "--drug-predicates")
        args.disease_predicates = parse_predicates(args.disease_predicates, DEFAULT_DISEASE_PREDICATES, "--disease-predicates")
    except ValueError as error:
        parser.error(str(error))
    return args


def main() -> int:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    if args.state_db is None:
        args.state_db = args.out_dir / ".robokop_focused_state.sqlite3"
    signature = json_cell({
        "protein_labels": PROTEIN_LABELS,
        "drug_predicates": args.drug_predicates,
        "disease_predicates": args.disease_predicates,
        "include_edge_properties": args.include_edge_properties,
    })
    store = Store(args.state_db, signature, args.reset_state)
    try:
        store.set_metadata("kg_metadata", json_cell(fetch_metadata(args.timeout)))
        download_positives(store, args)
        positives, endpoint_data = load_positives(store)
        if not positives:
            raise RuntimeError("No positive pairs were extracted. Inspect predicate allowlists and the live graph metadata.")
        assign_positive_splits(positives, args.heldout_fraction, args.seed)
        negatives = sample_negatives(positives, endpoint_data, args)
        examples = sorted(positives + negatives, key=lambda row: (row["split"], row["pair_type"], row["label"], row["pair_id"]))
        leakage = assert_disjoint(examples)

        write_csv(args.out_dir / "positive_edges.csv", RAW_FIELDS, raw_rows(store, examples))
        write_csv(args.out_dir / "examples.csv", EXAMPLE_FIELDS, examples)
        write_csv(args.out_dir / "train.csv", EXAMPLE_FIELDS, (row for row in examples if row["split"] == "train"))
        write_csv(args.out_dir / "heldout.csv", EXAMPLE_FIELDS, (row for row in examples if row["split"] == "heldout"))
        write_csv(
            args.out_dir / "heldout_positive_edges_to_remove_from_kg.csv", RAW_FIELDS,
            (row for row in raw_rows(store, examples) if row["split"] == "heldout"),
        )

        by_type_and_label: dict[str, int] = defaultdict(int)
        for row in examples:
            by_type_and_label[f"{row['split']}:{row['pair_type']}:label_{row['label']}"] += 1
        predicate_counts = dict(
            store.connection.execute("SELECT predicate, COUNT(*) FROM edges GROUP BY predicate ORDER BY predicate")
        )
        audit = {
            "endpoint": ENDPOINT,
            "metadata_endpoint": METADATA_ENDPOINT,
            "retrieved_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            "kg_metadata": json.loads(store.get_metadata("kg_metadata") or "{}"),
            "policy": {
                "protein_node_labels": list(PROTEIN_LABELS),
                "protein_drug_predicates": list(args.drug_predicates),
                "protein_disease_predicates": list(args.disease_predicates),
                "include_edge_properties": args.include_edge_properties,
                "explicitly_excluded_examples": [
                    "biolink:related_to", "biolink:associated_with", "biolink:affects",
                    "biolink:correlated_with", "biolink:occurs_together_in_literature_with",
                    "biolink:subclass_of",
                ],
            },
            "label_definition": {
                "1": "At least one selected predicate joins the protein and partner in this ROBOKOP snapshot.",
                "0": "No ROBOKOP edge of any predicate joins the protein and partner in this snapshot; this is not a claim of biological non-interaction.",
            },
            "split": {
                "method": "deterministic stratified pair-level edge split",
                "heldout_fraction": args.heldout_fraction,
                "seed": args.seed,
                "leakage_check": leakage,
            },
            "negative_sampling": {
                "negatives_per_positive": args.negatives_per_positive,
                "pool": "observed protein and partner nodes of the same pair type",
                "global_absence_check": "Each selected negative was checked against all ROBOKOP predicates before labeling.",
            },
            "counts": {
                "strict_positive_edges": store.connection.execute("SELECT COUNT(*) FROM edges").fetchone()[0],
                "positive_pairs": len(positives),
                "negative_pairs": len(negatives),
                "examples_total": len(examples),
                **by_type_and_label,
            },
            "edges_by_predicate": predicate_counts,
            "state_db": str(args.state_db),
        }
        (args.out_dir / "audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
        print(json.dumps(audit["counts"], indent=2))
        return 0
    finally:
        store.close()


if __name__ == "__main__":
    raise SystemExit(main())
