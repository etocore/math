"""Restore the original CPU simulator's pinned Aquarius inputs and check Git blob IDs."""
from pathlib import Path
import hashlib
import json
import urllib.request

HERE=Path(__file__).resolve().parent
BASE="https://raw.githubusercontent.com/aquariuslab/computer/274bd2b9a1f4435cca674fa5fd362c18f35e5f34/"
SPECIAL={"LICENSE.md":"LICENSE.md","aquarius_benchtop.scad":"prototype/cad/aquarius_benchtop.scad",
         "stackedNativeService.ts":"engine/runtime/src/stackedNativeService.ts"}
out=HERE/"upstream"
out.mkdir(exist_ok=True)
for name,sha in json.loads((HERE/"source-blobs.json").read_text()).items():
    if Path(name).name!=name:
        raise ValueError(name)
    path=out/name
    if path.exists():
        data=path.read_bytes()
    else:
        with urllib.request.urlopen(BASE+SPECIAL.get(name,"engine/src/"+name),timeout=60) as f:
            data=f.read()
    if hashlib.sha1(b"blob %d\0"%len(data)+data).hexdigest()!=sha:
        raise ValueError(f"Wrong source blob for {name}")
    if not path.exists():
        path.write_bytes(data)
    print("OK",name)
