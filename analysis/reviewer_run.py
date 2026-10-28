"""Offline standard-library replay."""
import argparse,csv,hashlib,json,platform,subprocess,sys
from pathlib import Path
root=Path(__file__).resolve().parent
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(script,*args):subprocess.run([sys.executable,'-I','-B',str(root/script),*map(str,args)],check=True)
def table(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.reader(f))
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--output',type=Path,required=True)
out=p.parse_args().output.resolve()
if out.exists():raise SystemExit('Choose a new output directory.')
manifest=json.loads((root/'checksums.json').read_text())
for n,h in manifest.items():
    if digest(root/n)!=h:raise SystemExit('Changed input: '+n)
out.mkdir(parents=True)
run('frozen/replay.py','--output',out/'clean_run')
run('layouts.py',root/'frozen',out/'witnesses')
for f in (out/'witnesses').iterdir():
    if digest(f)!=digest(root/'witnesses'/f.name):raise ValueError(f.name)
m=out/'math';m.mkdir()
run('math/verify_swapped_witnesses.py','--frozen',root/'frozen','--witnesses',out/'witnesses','--output',m/'witness.json')
run('math/sharp_linkage.py','--output',m)
run('math/independent_recurrence.py','--frozen',root/'frozen','--output',m)
run('math/verify_external_recurrence.py','--transfer',root/'Hu_transfer','--output',m/'external.json')
tables=['archive_design_contrast_benchmark.csv','archive_equal_input_benchmark.csv','independent_exact_controls.csv','sharp_linkage_depth.csv']
for n in tables:
    if table(root/'math'/n)!=table(m/n):raise ValueError(n)
receipt={'python':sys.version,'platform':platform.platform(),'verified_bundle_files':len(manifest),'frozen_v8':json.loads((out/'clean_run/replay_receipt.json').read_text()),'verified_comparison_tables':tables,'external':json.loads((m/'external.json').read_text()),'witnesses':json.loads((m/'witness.json').read_text())}
(out/'reviewer_receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf8')
print('PASS: archived and external comparisons, layout certificates and sharp theorem fixtures.')
