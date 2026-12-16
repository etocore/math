"""Audit a saved run, or test the analysis on synthetic data with --self-test."""
import json
import math
import sys
from pathlib import Path
import run


def audit(meta,rows,report):
    opts=meta["args"]
    n=opts["size"]
    names=set(run.ROUTES)
    if opts["compact"]:
        names.remove("trace")
    assert set(meta["routes"])==names
    assert list(run.RANKS)==list(meta["ranks"])
    assert len(rows)==opts["rounds"]*len(names)
    for r in range(opts["rounds"]):
        block=[b for b in rows if b["round"]==r]
        assert set(b["route"] for b in block)==names
        _,_,expected=run.inputs(n,opts["seed"]+r)
        sha=run.digest(expected)
        for b in block:
            assert b["n"]==n and b["seed"]==opts["seed"]+r
            assert b["sha256"]==sha and b["repeats"]>=1 and b["event_s"]>0
            assert b["scratch_B_pair"]==run.ROUTES[b["route"]][0]
            assert math.isclose(b["ns_pair"],1e9*b["event_s"]/(n*b["repeats"]))
            assert math.isclose(b["pairs_s"]*b["ns_pair"],1e9)
            if b["board_J"] is not None:
                assert b["energy_source"] in ("nvml_counter","sample_estimate")
                assert math.isclose(b["nJ_pair"],1e9*b["board_J"]/(n*b["repeats"]))
                assert math.isclose(b["board_W"]*b["wall_s"],b["board_J"])
            else:
                assert b["nJ_pair"] is None and b["board_W"] is None
    assert run.summary(rows)==report


def self_test():
    n=11027
    meta=dict(args=dict(size=n,seed=7,rounds=7,compact=False),ranks=run.RANKS,routes=run.ROUTES)
    rows=[]
    for r in range(7):
        x,y,expected=run.inputs(n,7+r)
        for i,code in enumerate(expected):
            assert run.RANKS[code]==11025//math.gcd(105,int(x[i])-int(y[i]))
        for j,(k,spec) in enumerate(run.ROUTES.items(),1):
            ns=j+r
            rows.append(dict(round=r,n=n,route=k,seed=7+r,sha256=run.digest(expected),
                             repeats=1,scratch_B_pair=spec[0],event_s=ns*n/1e9,
                             ns_pair=ns,pairs_s=1e9/ns,board_J=None,nJ_pair=None,
                             board_W=None,transfer_inclusive_ms=5,logical_GBs=3))
    report=run.summary(rows)
    audit(meta,rows,report)
    rows[0]["sha256"]="bad"
    try:
        audit(meta,rows,report)
    except AssertionError:
        print("PASS synthetic analysis, independent gcd check and corrupted digest rejection")
    else:
        raise RuntimeError("Corruption accepted")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    if sys.argv[1:]==["--self-test"]:
        self_test()
    else:
        for path in sys.argv[1:]:
            root=Path(path)
            meta=json.loads((root/"environment.json").read_text())
            rows=[json.loads(s) for s in (root/"blocks.jsonl").read_text().splitlines()]
            report=json.loads((root/"summary.json").read_text())
            audit(meta,rows,report)
            print("PASS",path,len(rows),"blocks")
