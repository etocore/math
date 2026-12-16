"""RTX 4070, matching input and output contract for all seven routes."""
import argparse
import hashlib
import json
import math
import platform
import random
import statistics as stats
import subprocess
import sys
import threading
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
# name -> (scratch bytes per pair, GPU launches in dependency order)
ROUTES = {
    "trace": (80, "publish_trace", "read_trace"),
    "checkpoint": (2, "publish_checkpoint", "read_checkpoint"),
    "joint": (1, "publish_joint", "read_code"),
    "direct_staged": (1, "publish_direct", "read_code"),
    "joint_fused": (0, "fused_joint"),
    "flat": (0, "flat"),
    "table": (0, "lookup"),
}
RANKS = (105, 315, 525, 1575, 735, 2205, 3675, 11025)
LUT = np.array([RANKS.index(11025 // math.gcd(105, d)) for d in range(105)], dtype=np.uint8)
BLOCK = 256


def digest(x):
    return hashlib.sha256(x).hexdigest()


def inputs(n, seed):
    rng = np.random.default_rng(seed)
    a, b = rng.integers(105, size=(2,n), dtype=np.uint8)
    # Include every ordered pair, even in smoke mode.
    a[:11025] = np.repeat(np.arange(105, dtype=np.uint8),105)
    b[:11025] = np.tile(np.arange(105, dtype=np.uint8),105)
    golden = LUT[np.maximum(a,b)-np.minimum(a,b)]
    return a, b, golden


def optional(command):
    try:
        return subprocess.check_output(command, cwd=ROOT, text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


class Meter:
    """Read-only board metrics. Match by PCI address, never by desktop index."""
    def __init__(self, pci):
        self.handle = None
        self.reason = None
        try:
            import pynvml as nv
            self.nv = nv
            nv.nvmlInit()
            self.handle = nv.nvmlDeviceGetHandleByPciBusId(pci)
        except Exception as e:
            self.reason = str(e)

    def read(self, suffix, *args):
        if self.handle is None:
            return None
        try:
            return int(getattr(self.nv, "nvmlDeviceGet"+suffix)(self.handle, *args))
        except (AttributeError, self.nv.NVMLError):
            return None

    def snapshot(self):
        return dict(temp_C=self.read("Temperature",0), power_limit_mW=self.read("EnforcedPowerLimit"),
                    clock_MHz=self.read("ClockInfo",0))

    def begin(self):
        self.stop = threading.Event()
        self.samples = []
        def poll():
            while not self.stop.is_set():
                w = self.read("PowerUsage")
                if w is not None:
                    self.samples.append([time.perf_counter(),w])
                self.stop.wait(0.1)
        self.thread = threading.Thread(target=poll,daemon=True)
        self.thread.start()
        self.e = self.read("TotalEnergyConsumption")
        self.t = time.perf_counter()

    def end(self):
        wall = time.perf_counter()-self.t
        e = self.read("TotalEnergyConsumption")
        self.stop.set()
        self.thread.join()
        joules = method = None
        samples = [(t-self.t, mw) for t,mw in self.samples if 0 <= t-self.t <= wall]
        if self.e is not None and e is not None and e>self.e:
            joules, method = (e-self.e)/1000, "nvml_counter"
        elif len(samples)>=5 and wall>=1:
            # Endpoint extension, trapezoid inside. Some boards smooth readings.
            pts = [(0,samples[0][1]), *samples, (wall,samples[-1][1])]
            joules = sum((t-s)*(u+v)/2000 for (s,u),(t,v) in zip(pts,pts[1:]))
            method = "sample_estimate"
        return dict(wall_s=wall, board_J=joules, board_W=joules/wall if joules else None,
                    energy_source=method, power_samples_s_mW=samples)


def verify(got, ref):
    if not np.array_equal(got,ref):
        i = int(np.argmax(got!=ref))
        raise RuntimeError(f"Mismatch at {i}: {got[i]} vs {ref[i]}")


def summary(rows):
    names = list(dict.fromkeys(r["route"] for r in rows))
    buckets = {k: [r for r in rows if r["route"]==k] for k in names}
    def med(k,f):
        vals=[v[f] for v in buckets[k] if v[f] is not None]
        return stats.median(vals) if len(vals)==len(buckets[k]) else None
    result = {}
    for k in names:
        result[k] = {f:med(k,f) for f in ("ns_pair","pairs_s","board_W","nJ_pair","transfer_inclusive_ms","logical_GBs")}
        result[k]["mad_ns_pair"]=stats.median(abs(r["ns_pair"]-result[k]["ns_pair"]) for r in buckets[k])
    # Compare within round. A ratio >1 favors the numerator's challenger.
    contrasts={}
    for a,b in [("joint","trace"),("joint","checkpoint"),("joint","direct_staged"),
                ("joint_fused","flat"),("joint_fused","table"),("joint","flat"),("joint","table")]:
        if a not in buckets or b not in buckets:
            continue
        ratios=[y["ns_pair"]/x["ns_pair"] for x,y in zip(buckets[a],buckets[b],strict=True)]
        rng=random.Random(171)
        boot=sorted(stats.median(rng.choices(ratios,k=len(ratios))) for _ in range(4000))
        contrasts[a+"_speedup_over_"+b]=dict(median=stats.median(ratios),
            bootstrap95=[boot[99],boot[3899]] if len(ratios)>=7 else None, paired=ratios)
    return {"medians":result,"contrasts":contrasts}


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--device",type=int,default=0)
    p.add_argument("--size",type=int,default=4194304)
    p.add_argument("--seconds",type=float,default=2.0)
    p.add_argument("--rounds",type=int,default=9)
    p.add_argument("--seed",type=int,default=713021)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--smoke",action="store_true")
    p.add_argument("--compact",action="store_true",help="Omit 80-byte trace for large arrays")
    args=p.parse_args()
    if args.smoke:
        args.size,args.seconds,args.rounds=11027,0.005,1
    n=args.size
    if not (11025<=n<=400000000 and 0<args.seconds<=60 and 1<=args.rounds<=100):
        p.error("Invalid size, seconds, or rounds")
    import cupy as cp
    dev=cp.cuda.Device(args.device)
    dev.use()
    rt=cp.cuda.runtime
    prop=rt.getDeviceProperties(args.device)
    name=prop["name"].decode() if isinstance(prop["name"],bytes) else prop["name"]
    if name.removeprefix("NVIDIA ")!="GeForce RTX 4070":
        raise SystemExit("Expected desktop RTX 4070, got "+name+". Check --device.")
    meter=Meter(dev.pci_bus_id)
    routes=dict(ROUTES)
    if args.compact:
        del routes["trace"]
    source=(ROOT/"routes.cu").read_text(encoding="utf-8")
    module=cp.RawModule(code=source,options=("-std=c++17",),backend="nvrtc")
    kernels={k:module.get_function(k) for spec in routes.values() for k in spec[1:]}
    kernels["roundtrip"]=module.get_function("roundtrip")
    free,total=rt.memGetInfo()
    width=max(v[0] for v in routes.values())
    if n*(width+3)+105>0.70*free:
        raise SystemExit("Exceeds 70% of free GPU memory. Reduce --size or use --compact.")
    args.out.mkdir(parents=True, exist_ok=False)
    def write(file,data):
        (args.out/file).write_text(json.dumps(data,indent=2,default=str)+"\n",encoding="utf-8")
    meta=dict(device=name, pci=dev.pci_bus_id, compute=dev.compute_capability,
        host=platform.system()+" "+platform.release(),python=sys.version, numpy=np.__version__,
        cupy=cp.__version__, runtime=rt.runtimeGetVersion(),driver_api=rt.driverGetVersion(),
        driver=optional(["nvidia-smi","--query-gpu=driver_version","--format=csv,noheader"]),
        commit=optional(["git","rev-parse","HEAD"]), args=vars(args), free_B=free,total_B=total,
        allocated_payload_B=(width+3)*n+105, block=BLOCK,ranks=RANKS, meter_error=meter.reason,
        source_hashes={f:digest((ROOT/f).read_bytes()) for f in ("run.py","routes.cu","suite.py","audit.py")},
        packages=optional([sys.executable,"-m","pip","list","--format=freeze"]),
        initial=meter.snapshot(),routes=routes)
    write("environment.json",meta)
    a,b,out=[cp.empty(n,dtype=cp.uint8) for _ in range(3)]
    tmp=cp.empty(width*n,dtype=cp.uint8)
    table=cp.asarray(LUT)
    params=(a,b,tmp,out,table,np.uint32(n))
    grid=((n+BLOCK-1)//BLOCK,)
    def launch(k):
        kernels[k](grid,(BLOCK,),params)
    sync=cp.cuda.Stream.null.synchronize
    def batch(ops,iters):
        start,end=cp.cuda.Event(),cp.cuda.Event()
        start.record()
        for _ in range(iters):
            for op in ops:
                launch(op)
        end.record()
        end.synchronize()
        return cp.cuda.get_elapsed_time(start,end)/1000
    rows=[]
    order=list(routes)
    random.Random(args.seed).shuffle(order)
    for r in range(args.rounds):
        x,y,ref=inputs(n,args.seed+r)
        a.set(x); b.set(y); sync()
        launch("roundtrip")
        verify(out.get(),ref)
        # Full trace readback for first 11,025 pairs, outside timing.
        if "trace" in routes:
            launch("publish_trace")
            trace=tmp.reshape(80,n)[:,:11025].get()
            for c,arr in enumerate((x,y)):
                for t in range(35):
                    w=(arr[:11025].astype(np.uint16)+3*t)%105
                    verify(trace[2*t+c],w%3)
                    if t%7==0:
                        verify(trace[70+2*(t//7)+c],w)
        shift=r%len(order)
        for k in order[shift:]+order[:shift]:
            scratch,*ops=routes[k]
            out.fill(255)
            batch(ops,3)
            verify(out.get(),ref)
            trial=batch(ops,8)
            count=max(1,min(200000,round(8*args.seconds/max(trial,1e-6))))
            out.fill(255)
            before=meter.snapshot()
            sync()
            meter.begin()
            elapsed=batch(ops,count)
            power=meter.end()
            after=meter.snapshot()
            verify(out.get(),ref)
            verify(a.get(),x); verify(b.get(),y)
            # One host-to-device + result return in preallocated buffers.
            host=np.empty_like(ref)
            sync()
            t0=time.perf_counter()
            a.set(x); b.set(y)
            for op in ops:
                launch(op)
            out.get(out=host)
            sync()
            e2e=(time.perf_counter()-t0)*1000
            verify(host,ref)
            if elapsed<=0:
                raise RuntimeError("Zero GPU time")
            done=n*count
            row=dict(route=k, round=r, seed=args.seed+r, n=n, repeats=count, event_s=elapsed,
                ns_pair=1e9*elapsed/done,pairs_s=done/elapsed,transfer_inclusive_ms=e2e,
                scratch_B_pair=scratch,logical_GBs=done*(3+2*scratch+(k=="table"))/elapsed/1e9,
                nJ_pair=1e9*power["board_J"]/done if power["board_J"] else None,
                before=before,after=after,sha256=digest(host),**power)
            rows.append(row)
            with (args.out/"blocks.jsonl").open("a",encoding="utf-8") as f:
                print(json.dumps(row),file=f)
            print(r,k,count,round(row["ns_pair"],4),"ns/pair",power["energy_source"],flush=True)
    results=summary(rows)
    write("summary.json",results)
    print("PASS",len(rows),"blocks. Inspect environment.json and blocks.jsonl before reporting.")


if __name__=="__main__":
    main()
