"""Pairwise PLACO+ MAGMA results from the six FUMA SNP2GENE jobs."""
from portal import root, returned_jobs, write

patterns = dict(gene="magma.genes.out", set="magma.gsa.out",
                specific="magma_exp*ts_avg*.out", general="magma_exp*ts_general*.out")

def load(path, job, y, x, cfg):
    rows = []
    with path.open(encoding="utf-8-sig") as f:
        lines = (line.split() for line in f if line.strip() and not line.lstrip().startswith("#"))
        header = next(lines)
        i = header.index("P")
        for fields in lines:
            if fields[i] == "NA":
                continue
            p = float(fields[i])
            if not 0 <= p <= 1:
                raise ValueError(f"Bad P in {path}: {fields}")
            values = dict(zip(header, fields))
            rows.append(dict(job=job, Y=y, X=x, N_proxy=cfg.get("N",""), item=fields[0],
                             label=" ".join(fields[i+1:]) or fields[0], P=p,
                             **{k:values.get(k,"") for k in ("CHR","START","STOP","NSNPS","ZSTAT","NGENES","BETA","BETA_STD","SE")}))
    if not rows:
        raise ValueError(f"No usable P values in {path}")
    return rows

def adjust(rows, scope):
    rows.sort(key=lambda r:r["P"])
    n=len(rows)
    q=1
    for i in range(n,0,-1):
        r=rows[i-1]
        q=min(q,n*r["P"]/i)
        r["BH_"+scope]=q
        r["Bonf_"+scope]=min(1,n*r["P"])

def main():
    jobs=returned_jobs()
    files={}
    missing=[]
    for title,y,x,p,d,cfg in jobs:
        for cat,pattern in patterns.items():
            paths=list(d.glob(pattern))
            if cat=="set" and not paths:
                paths=list(d.glob("magma.sets.out"))
            if len(paths)!=1:
                missing.append(f"{title}: expected one {pattern}, found {len(paths)}")
            else:
                files[title,cat]=paths[0]
    if missing:
        raise ValueError("Check Perform MAGMA and GTEx outputs in FUMA.\n"+"\n".join(missing))
    out=root/"11_magma"
    summary=[]
    for cat in patterns:
        all_rows=[]
        for title,y,x,p,d,cfg in jobs:
            path=files[title,cat]
            rows=load(path,title,y,x,cfg)
            adjust(rows,"pair")
            summary.append(dict(job=title,category=cat,tests=len(rows),nominal=sum(r["P"]<.05 for r in rows),
                BH_pair=sum(r["BH_pair"]<.05 for r in rows),Bonf_pair=sum(r["Bonf_pair"]<.05 for r in rows),
                top=rows[0]["label"],min_P=rows[0]["P"],N_proxy=cfg.get("N",""),source=str(path)))
            all_rows.extend(rows)
        adjust(all_rows,"six_pairs")
        write(out/f"MAGMA_{cat}.tsv",all_rows)
    write(out/"MAGMA_summary.tsv",summary)
    print("MAGMA summary:",out/"MAGMA_summary.tsv")

if __name__=="__main__":
    main()
