"""Check layouts and endpoints offline. Pass an edge directory to check all steps."""
from pathlib import Path
import csv
import hashlib
import json
import sys

from retrace import roots, goals

HERE = Path(__file__).resolve().parent

def verify(edges=None):
    wrappers = list(csv.DictReader((HERE / 'imports.tsv').read_text().splitlines(), delimiter='\t'))
    reference = list(csv.DictReader((HERE.parent / 'sources/targets.tsv').read_text().splitlines(), delimiter='\t'))
    assert len(wrappers) == len(reference) == 56
    assert all((a['project'],a['wrapper']) == (b['project'],b['module']) for a,b in zip(wrappers,reference))
    assert all('-' not in row.values() for row in wrappers)
    hashes = {name:digest for digest,name in
              (line.split() for line in (HERE / 'paths.sha256').read_text().splitlines())}
    rows = list(csv.DictReader((HERE / 'paths.csv').read_text().splitlines()))
    assert set(roots) == {r['proof'] for r in rows} and len(rows) == 4
    count = steps = 0
    for row in rows:
        proof = row.pop('proof')
        path = HERE / (proof + '.witnesses.json')
        assert hashlib.sha256(path.read_bytes()).hexdigest() == hashes[path.name]
        chains = json.loads(path.read_text())
        assert set(goals) == set(row) == set(chains)
        need = {}
        for target, sequence in chains.items():
            assert sequence[0] == roots[proof] + ".w765667"
            assert sequence[-1] == "w357961." + goals[target]
            assert len(sequence)-1 == int(row[target]) > 0
            for a,b in zip(sequence,sequence[1:]):
                need.setdefault(a.encode(),set()).add(b.encode())
            count += 1
        steps += sum(map(len,need.values()))
        if edges is not None:
            with (edges / (proof + '.edges')).open('rb') as graph:
                for line in graph:
                    name, _, rest = line.rstrip(b'\n').partition(b'\t')
                    if name in need:
                        assert need.pop(name) <= set(rest.split(b'\t')), name
            assert not need, need
    print(count, 'paths checked,', steps, 'distinct steps counted across the four graphs.')
    print('All steps found in the supplied edges.' if edges else 'Offline check of endpoints, digests and lengths only.')

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else None)
