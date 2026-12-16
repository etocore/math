"""Launch the 4070 suite and package measured receipts locally."""
from pathlib import Path
import argparse
import json
import subprocess
import sys
import time
import zipfile

ROOT=Path(__file__).resolve().parent


def call(*args):
    subprocess.run([sys.executable,*map(str,args)],check=True,cwd=ROOT)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--device",type=int)
    p.add_argument("--smoke-only",action="store_true")
    p.add_argument("--large",action="store_true",help="Also run compact 202M and 329,252,864 pair controls.")
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    call("phase_reference.py")
    call("audit.py","--self-test")
    import cupy as cp
    devices=[]
    for i in range(cp.cuda.runtime.getDeviceCount()):
        name=cp.cuda.runtime.getDeviceProperties(i)["name"]
        if isinstance(name,bytes):
            name=name.decode()
        print(i,name)
        if name.removeprefix("NVIDIA ")=="GeForce RTX 4070":
            devices.append(i)
    if args.device is None and len(devices)==1:
        args.device=devices[0]
    if args.device not in devices:
        raise SystemExit("Select a detected desktop RTX 4070 with --device INDEX.")
    folder=(args.out or ROOT/time.strftime("results-%Y%m%d-%H%M%S")).resolve()
    folder.mkdir(parents=True,exist_ok=False)
    jobs=[("smoke",["--smoke"])]
    if not args.smoke_only:
        for n in (1048576,4194304,16777216):
            jobs.append((str(n),["--size",n,"--rounds",9,"--seconds",2]))
        if args.large:
            for n in (202000000,329252864):
                jobs.append((str(n),["--size",n,"--compact","--rounds",7,"--seconds",2]))
    lines=["# Aquarius 105 local measurements","",
           "Each query returns one joint image size code. Timing includes all GPU kernels in the route.",
           "The trace route also exports and checks a 35-tick transcript. See README.md for controls.",
           "Smoke is a correctness check only."]
    def num(x):
        return f"{x:.5g}" if x is not None else "unavailable"
    for job,options in jobs:
        d=folder/job
        call("run.py","--device",args.device,"--out",d,*options)
        call("audit.py",d)
        if job=="smoke":
            continue
        rows=[json.loads(x) for x in (d/"blocks.jsonl").read_text().splitlines()]
        res=json.loads((d/"summary.json").read_text())
        lines+=["",f"## {int(job):,} pairs","",
                "| Route | ns/pair | MAD | M pairs/s | transfer-inclusive ms | logical GB/s | board W | nJ/pair | energy source |",
                "|---|---:|---:|---:|---:|---:|---:|---:|---|"]
        for k,m in res["medians"].items():
            values=[m["ns_pair"],m["mad_ns_pair"],m["pairs_s"]/1e6,m["transfer_inclusive_ms"],
                    m["logical_GBs"],m["board_W"],m["nJ_pair"]]
            sources=", ".join(sorted({r["energy_source"] or "unavailable" for r in rows if r["route"]==k}))
            lines.append("| "+k+" | "+" | ".join(map(num,values))+" | "+sources+" |")
        lines+=["","Paired time ratios above one favor the first route. Intervals are descriptive paired bootstrap estimates.",""]
        for label,v in res["contrasts"].items():
            lo,hi=v["bootstrap95"]
            lines.append(f"- {label.replace('_speedup_over_', ' vs ')}  {v['median']:.4f}× [{lo:.4f}, {hi:.4f}]")
        if any(r["wall_s"]<1 for r in rows):
            lines+=["","Short measurement window detected. Treat power and energy as provisional."]
        (folder/"REPORT.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    if args.smoke_only:
        (folder/"REPORT.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    dest=folder/"receipts.zip"
    with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_DEFLATED) as z:
        z.write(folder/"REPORT.md","REPORT.md")
        for job,_ in jobs:
            for f in ("environment.json","blocks.jsonl","summary.json"):
                z.write(folder/job/f,job+"/"+f)
    print("Validated local report",folder/"REPORT.md","and",dest)


if __name__=="__main__":
    main()
