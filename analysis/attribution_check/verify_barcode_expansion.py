"""Audit barcode expansion and sequence attribution in the deposited Chen/Hu tables.

Run from the review package or source workspace. Requires the original input tables
for the locked analysis, extracted center metadata, its public parsing module and this
directory's version-pinned unmelted manifest. No sequence or barcode is written out.
"""
import argparse
import csv
import hashlib
import io
import json
import runpy
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

def csv_rows(data):
    return csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""))

def retrieve(item):
    name, info = item
    with urllib.request.urlopen(info["url"], timeout=50) as response:
        data = response.read()
    assert len(data) == info["size"]
    assert "md5:" + hashlib.md5(data).hexdigest() == info["checksum"]
    return name,data

def clean(value):
    return "" if value in ("NA", "") else value

def signatures(rows, sample):
    assignments = defaultdict(set)
    fields = [f for f in rows.fieldnames if f not in ("barcodes", "")]
    copies = 0
    row_count = 0
    for row in rows:
        row_count += 1
        signature = tuple(clean(row[f]) for f in fields)
        for bc in row["barcodes"].split(","):
            bc = bc.strip().removeprefix(sample + "_")
            assert bc
            copies += 1
            assignments[bc].add(signature)
    return fields,assignments,copies,row_count

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--transfer", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args=parser.parse_args()
    here=Path(__file__).resolve().parent
    manifest=json.loads((here/"unmelted_manifest.json").read_text())
    lib=runpy.run_path(str(args.transfer))
    metadata=defaultdict(list)
    for record in lib["read_rows"](args.source/"cleaned_center_metadata.csv"):
        metadata[record["sample"]].append(record)
    out={}
    with ThreadPoolExecutor(max_workers=4) as pool:
        source_inputs=dict(pool.map(retrieve, manifest.items()))
    for sample in sorted(metadata):
        prefix="enclone_"+sample.lower()+"_complete_pcell"
        raw=source_inputs[prefix+".csv"]
        flat=(args.source/(prefix+"_melt.csv")).read_bytes()
        fields, a, n_members, n_raw = signatures(csv_rows(raw),sample)
        fields2, b, n_flat_members, n_flat = signatures(csv_rows(flat),sample)
        assert fields==fields2 and len(fields)==29
        changed={bc for bc in set(a)|set(b) if a.get(bc)!=b.get(bc)}
        class_pos=[fields.index(k) for k in ["group_id","clonotype_id","exact_subclonotype_id"]]
        def cls(sig):
            return tuple(sig[i] for i in class_pos)
        by_class=defaultdict(set)
        for bc,sg in a.items():
            for sig in sg: by_class[cls(sig)].add(bc)
        er=lib["index_records"](csv_rows(flat),"barcodes")
        ar={k:lib["index_records"](lib["read_rows"](args.source/(sample+"_bcr_"+k+"_igblast_db-pass.tsv"),"\t"),"sequence_id") for k in ("heavy","light")}
        c=Counter()
        for bc,mr in lib["index_records"](metadata[sample],"cell").items():
            if len(mr)!=1 or not lib["GC_ID"].fullmatch(mr[0]["GC.call"]) or len(er.get(bc,()))!=1:continue
            enrow=er[bc][0]
            ep=lib["enclone_pair"](enrow)
            if not ep or any(len(ar[k].get(bc,()))!=1 for k in ar):continue
            labels={k:lib["mature_label"](ar[k][bc][0],ep[k],k) for k in ar}
            if any(v is None for v in labels.values()):continue
            c["eligible_cells"]+=1
            c["eligible_cells_with_different_unmelted_assignment"]+=bc in changed
            c["eligible_multicell_exact_class"]+=len(by_class[tuple(enrow[k] for k in fields if k in ("group_id","clonotype_id","exact_subclonotype_id"))])>1
            for k in ar:
                seq=ar[k][bc][0]["sequence"]
                c[k+"_AIRR_entire_sequence_identical_to_enclone_VJ"]+=seq==ep[k][0]
                c[k+"_AIRR_entire_sequence_contains_enclone_VJ"]+=ep[k][0] in seq
        out[sample]={"unmelted_sha256":hashlib.sha256(raw).hexdigest(),"melted_sha256":hashlib.sha256(flat).hexdigest(),"raw_rows":n_raw,"raw_barcode_memberships":n_members,"unique_raw_barcodes":len(a),"raw_barcodes_with_multiple_signatures":sum(len(v)>1 for v in a.values()),"melted_rows":n_flat,"melted_memberships":n_flat_members,"unique_melted_barcodes":len(b),"all_barcodes_differing_on_any_nonbarcode_field":len(changed),**dict(c)}
    sums={k:sum(row[k] for row in out.values()) for k,v in next(iter(out.values())).items() if isinstance(v,int)}
    receipt={"source_record":"https://doi.org/10.5281/zenodo.22179887","assignment_comparison":"barcode plus all 29 named non-barcode CSV fields (ignoring a blank row-index column) after normalizing empty/NA; identical repeated source memberships collapsed for assignment comparison","script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),"counts":sums,"samples":out}
    receipt["source_dependencies"] = {
        "spatial_metadata_sha256": hashlib.sha256((args.source/"cleaned_center_metadata.csv").read_bytes()).hexdigest(),
        "locked_pipeline_sha256": hashlib.sha256(args.transfer.read_bytes()).hexdigest(),
        "mature_annotation_tables_sha256": {f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                                             for f in sorted(args.source.glob("*_igblast_db-pass.tsv"))}
    }
    assert len(receipt["source_dependencies"]["mature_annotation_tables_sha256"]) == 20
    assert sums["all_barcodes_differing_on_any_nonbarcode_field"] == 0
    assert sums["raw_barcodes_with_multiple_signatures"] == 0
    assert sums["heavy_AIRR_entire_sequence_identical_to_enclone_VJ"] == sums["eligible_cells"]
    assert sums["light_AIRR_entire_sequence_identical_to_enclone_VJ"] == sums["eligible_cells"]
    print(json.dumps(sums,indent=2))
    args.output.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf8")
    assert sums["eligible_cells"]==2217
    assert sums["eligible_cells_with_different_unmelted_assignment"]==0
if __name__=="__main__":main()
