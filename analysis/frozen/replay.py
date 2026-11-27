"""Reproduce the five calculations used in the sampling manuscript."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys


ROOT=Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read_manifest():
    manifest=json.loads((ROOT/'manifest.json').read_text(encoding='utf-8'))
    for record in manifest['members']:
        path=ROOT/record['path']
        if not path.is_file() or path.stat().st_size!=record['bytes'] or digest(path)!=record['sha256']:
            raise ValueError(f"Packaged file differs from the manifest: {record['path']}")
    return manifest


def run(name,*arguments):
    subprocess.run([sys.executable,'-B',str(ROOT/'code'/name),*map(str,arguments)],check=True)


def replay(destination):
    manifest=read_manifest()
    destination.mkdir(parents=True,exist_ok=False)
    snapshot=ROOT/'inputs/cohort_spectra.json'
    historical=ROOT/'inputs/historical'
    witness=ROOT/'inputs/witness/synthetic_count_witness.json'
    construction=ROOT/'inputs/witness/construction_receipt.json'
    mechanism=destination/'mechanism'
    bounds=destination/'overlap_bounds.csv'

    run('pair_mechanism.py',snapshot,mechanism,'--verify-v5',historical)
    run('sharp_bounds.py',snapshot,mechanism/'summary.json',bounds)
    run('verify.py',snapshot,witness,construction,destination/'verification_receipt.json')
    run('depth_witness.py',snapshot,witness,construction,destination/'depth_differences.csv')
    run('compare.py',mechanism/'mechanism_by_depth.csv',destination/'baselines','--spectra',snapshot)

    # The frozen JSON results were written on Windows. Match their line endings
    # wherever the replay runs, without changing the writers or other output bytes.
    for path in (mechanism/'summary.json',destination/'verification_receipt.json',
                 destination/'baselines/sampling_comparators_summary.json'):
        archive_bytes=path.read_bytes().replace(b'\r\n',b'\n').replace(b'\n',b'\r\n')
        path.write_bytes(archive_bytes)

    reference=ROOT/'reference'
    matched=[]
    for path in sorted(reference.rglob('*')):
        if not path.is_file():
            continue
        relative=path.relative_to(reference)
        received=destination/relative
        if not received.is_file() or received.read_bytes()!=path.read_bytes():
            raise ValueError(f'Computed result differs from reference: {relative.as_posix()}')
        matched.append({'path':relative.as_posix(),'sha256':digest(received)})
    actual={p.relative_to(destination).as_posix() for p in destination.rglob('*') if p.is_file()}
    assert actual=={m['path'] for m in matched},'Unexpected generated files.'
    receipt={'integrity_checked_members':len(manifest['members']),'byte_identical_outputs':len(matched),
             'outputs':matched}
    (destination/'replay_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n',
                                                   encoding='utf-8',newline='\n')
    print(f"Verified {receipt['integrity_checked_members']} bundle members and reproduced {len(matched)} outputs byte for byte.")


if __name__=='__main__':
    check=ArgumentParser(description=__doc__)
    check.add_argument('--output',required=True,type=Path,help='Separate directory that does not yet exist.')
    args=check.parse_args()
    replay(args.output.resolve())
