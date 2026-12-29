"""Stream only selected MRI columns from UKB. Caches stay local to the project."""
from pathlib import Path
import gzip, csv, os, json, sys
project = Path(__file__).resolve().parents[2]
rap = project.parents[1]/"data/phe/ukb/phe/rap"
out = project/"analysis/13_individual/mri/inputs"
out.mkdir(parents=True, exist_ok=True)
def extract(raw, cols, name):
    cache = out/(name+".tsv")
    meta = cache.with_suffix(".json")
    key = dict(fields=cols, bytes=raw.stat().st_size, mtime=raw.stat().st_mtime_ns, path=str(raw))
    if cache.exists() and meta.exists() and json.loads(meta.read_text())==key:
        return
    tmp=cache.with_suffix(".tmp")
    with gzip.open(raw,"rb") as src, tmp.open("wb") as f:
        header=src.readline().rstrip(b"\r\n").decode("utf-8-sig").split("\t")
        ids=[header.index(k) for k in cols]
        end=max(ids)+1
        f.write(("\t".join(cols)+"\n").encode())
        for n,line in enumerate(src,1):
            r=line.rstrip(b"\r\n").split(b"\t",end)
            if len(r)<end: raise ValueError(f"Truncated row {n}")
            if r[ids[1]] in (b"",b"NA") and name=="visit": continue
            f.write(b"\t".join(r[j] for j in ids)+b"\n")
            if n%50000==0: print(name,n,flush=True)
    tmp.replace(cache)
    meta.write_text(json.dumps(key))
if __name__=="__main__":
    tasks=sys.argv[1:] or ["visit","mri"]
    if "visit" in tasks:
        extract(rap/"raw/pheno.tab.gz",["eid","p53_i2","p54_i2","p21003_i2"],"visit")
    if "mri" in tasks:
        with (project/"reference/mri/dictionary.csv").open(encoding="utf8") as f:
            cols=["p"+r["field_id"]+"_i2" for r in csv.DictReader(f)]
        extract(rap/"img.tab.gz",["eid","p26521_i2"]+cols,"mri")
