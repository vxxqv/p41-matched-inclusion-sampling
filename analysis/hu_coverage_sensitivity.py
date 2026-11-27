"""Disentangle mature-region coverage and complete-case ascertainment."""
import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

from hu_spatial_transfer import (
    CODING, GC_ID, SAMPLES, cells_in, collect_cells, compare, enclone_pair,
    index_records, mature_label, read_rows, translate, write_rows,
)


def full_label(entry):
    nucleotide, protein = entry
    if len(nucleotide) % 3 != 1 or not CODING.fullmatch(nucleotide):
        return None
    coding = nucleotide[:-1]
    if "*" in protein or translate(coding) != protein:
        return None
    return protein, coding


def leader_tables(source, metadata, sample):
    e_rows = index_records(read_rows(
        source / f"enclone_{sample.lower()}_complete_pcell_melt.csv",
    ), "barcodes")
    a_rows = {
        kind: index_records(read_rows(
            source / f"{sample}_bcr_{kind}_igblast_db-pass.tsv", "\t",
        ), "sequence_id")
        for kind in ("heavy", "light")
    }
    full = defaultdict(lambda: defaultdict(Counter))
    matched = defaultdict(lambda: defaultdict(Counter))
    for barcode, records in metadata.items():
        e_candidates = e_rows.get(barcode, ())
        if len(records) != 1 or len(e_candidates) != 1:
            continue
        center = records[0]["GC.call"]
        if not GC_ID.fullmatch(center):
            continue
        pair = enclone_pair(e_candidates[0])
        if pair is None:
            continue
        labels = [full_label(pair[kind]) for kind in ("heavy", "light")]
        if any(label is None for label in labels):
            continue
        proteins, nucleotides = map(tuple, zip(*labels, strict=True))
        full[center][proteins][nucleotides] += 1
        a_candidates = {kind: rows.get(barcode, ()) for kind, rows in a_rows.items()}
        if all(len(rows) == 1 and mature_label(rows[0], pair[kind], kind) is not None
               for kind, rows in a_candidates.items()):
            matched[center][proteins][nucleotides] += 1
    return full, matched


def result(sample, tables, centers, depth, case):
    output = compare([tables[center] for center in centers], depth)
    return {"sample": sample, "case": case, "depth": depth, **output,
            "pooled_percent": float(100 * output["pooled"]),
            "one_center_percent": float(100 * output["one_center"]),
            "contrast_pp": float(100 * output["contrast"])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--metadata", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    metadata = defaultdict(list)
    for row in read_rows(args.metadata):
        metadata[row["sample"]].append(row)
    rows, scope = [], []
    for sample in SAMPLES:
        keyed = index_records(metadata[sample], "cell")
        mature, record = collect_cells(args.source, keyed, sample)
        full, matched = leader_tables(args.source, keyed, sample)
        depth = record["depth"]
        scope.append({
            "sample": sample,
            "leader_inclusive_cells_by_center": {gc: cells_in(table) for gc, table in full.items()},
            "leader_inclusive_common_cells_by_center": {gc: cells_in(table) for gc, table in matched.items()},
        })
        if depth is not None:
            centers = [gc for gc, table in mature.items() if cells_in(table) >= depth]
            identical_cells = all(cells_in(matched[gc]) == cells_in(mature[gc]) for gc in centers)
            if identical_cells:
                rows.append(result(sample, mature, centers, depth, "mature_original"))
                rows.append(result(sample, matched, centers, depth, "leader_same_cells"))
            else:
                scope[-1]["same_cell_region_check"] = "incomplete leader-inclusive translation coverage"
            rows.append(result(sample, full, centers, depth, "leader_same_centers_enlarged"))
        for k in range(20, 1, -1):
            centers = sorted(gc for gc, table in full.items() if cells_in(table) >= k)
            if len(centers) >= 2:
                rows.append(result(sample, full, centers, k, "leader_enlarged_max_depth"))
                break
    write_rows(args.output / "exploratory_region_and_ascertainment.csv", rows)
    (args.output / "exploratory_region_scope.json").write_text(
        json.dumps(scope, indent=2) + "\n", encoding="utf-8",
    )


if __name__ == "__main__":
    main()
