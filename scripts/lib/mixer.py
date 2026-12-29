#!/usr/bin/env python3
"""Cross-trait MiXeR v2.2.1: EA components x paired beverage preferences (Linux/WSL)."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import gzip
import hashlib
import json
import math
import os
import re
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
import threading
from contextlib import nullcontext, contextmanager, ExitStack

HERE = Path(__file__).resolve().parent
DATA_ROOT = HERE.parents[3]
PREP = HERE / "mixer_prepare.sh"
DRINK = dict(G738="coffee_diff", G855="tea_diff", G740="coffee_with_sugar",
             G741="coffee_without_sugar", G857="tea_with_sugar", G858="tea_without_sugar")
EDU = dict(edu=0, cog=257700, noncog=510795, edu_noukb=0)
REF = "1000G.EUR.QC."
VERSION = "2.2.1"
IMAGE = "ghcr.io/precimed/gsa-mixer:" + VERSION
NREP = 20
SOURCE = "https://media.githubusercontent.com/media/comorment/mixer/a4104bf34ed0509a6daa5b06594c40f0b655871c/"
MANIFEST = HERE / "mixer_lfs.tsv"


def args_cli():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices="status check fetch prep pilot uni bi all report".split())
    p.add_argument("--edu", nargs="+", choices=EDU, default=["edu"])
    p.add_argument("--flt", nargs="+", choices=DRINK, default=list(DRINK))
    p.add_argument("--gwas", type=Path, default=(DATA_ROOT / "data/gwas"))
    p.add_argument("--out", type=Path, default=HERE.parent.parent / "analysis/04_mixer")
    p.add_argument("--ref", type=Path, default=(DATA_ROOT / "data/ldref/mixer/1000G_EUR_Phase3_plink"))
    p.add_argument("--sif", type=Path, default=(DATA_ROOT / "software/linux/mixer/mixer-2.2.1.sif"))
    p.add_argument("--runtime", choices=["auto","apptainer","singularity","docker"], default="auto")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--jobs", type=int, choices=(1,2,3), default=int(os.environ.get("MIXER_JOBS","1")),
                   help="Concurrent single-trait replicates (tests are serialized)")
    p.add_argument("--workers", type=int, default=6, choices=range(1,13),
                   help="Parallel HTTP/1.1 ranges during fetch (default 6)")
    p.add_argument("--rep", type=int, choices=range(1, NREP+1), help="Run a single replicate for uni or bi")
    p.add_argument("--ref-only", action="store_true", help="Skip SIF download, e.g., for Docker")
    p.add_argument("--verify", action="store_true", help="Check SHA256 of all official reference files")
    p.add_argument("--noukb-n", type=int, help="Fallback N only for verified edu_noukb missing N")
    p.add_argument("--single", choices=["edu","cog","noncog","G741","G858"])
    a = p.parse_args()
    if a.single:
        if a.step!="uni" or a.rep:
            p.error("--single only supports full uni replicates")
        a.jobs = 1
        a.threads = min(a.threads,10)
        os.environ["PATH"] += os.pathsep + os.path.expanduser("~/.local/bin") + os.pathsep + os.path.expanduser("~/apptainer/bin") + ":/opt/apptainer/bin:/usr/local/apptainer/bin"
        for k in ("out","ref","gwas","sif"):
            if os.getenv("MIXER_"+k.upper()):
                setattr(a,k,Path(os.environ["MIXER_"+k.upper()]))
    if a.step in ("uni","bi","all"):
        cpus = len(os.sched_getaffinity(0))
        a.jobs = min(a.jobs,cpus) if a.step != "bi" else 1
        a.threads = min(a.threads,max(1,cpus//a.jobs))
        print(f"MiXeR: {a.jobs} jobs x {a.threads} threads, single test slot",flush=True)
    if a.rep and a.step not in ("uni","bi"):
        p.error("--rep is for uni or bi only")
    if a.ref_only and a.step!="fetch":
        p.error("--ref-only is for fetch only")
    if a.threads < 1 or (a.noukb_n is not None and a.noukb_n < 1):
        p.error("Invalid thread count or N")
    for k in ["ref","sif","gwas","out"]:
        setattr(a, k, getattr(a,k).resolve())
    a.edu, a.flt = list(dict.fromkeys(a.edu)), list(dict.fromkeys(a.flt))
    a.traits = [a.single] if a.single else a.edu + a.flt
    a.out.mkdir(parents=True, exist_ok=True)
    return a


def table(path, rows):
    if not rows:
        return
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False, newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    Path(f.name).replace(path)


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(4*1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def source(a, name):
    return a.gwas / ("flt" if name in DRINK else "ses") / "common" / name / "gwas" / (name+".gz")


def stamp(p):
    st = p.stat()
    return [str(p), st.st_size, st.st_mtime_ns]


def inputs(a, name):
    p = source(a,name)
    build = Path(str(p)+".grch").read_text().strip()
    if build != "38":
        raise ValueError(f"Need GRCh38 project input: {p} (.grch={build})")
    with gzip.open(p,"rt") as f:
        if f.readline().split()[:9] != "SNP CHR POS EA NEA EAF N BETA SE".split():
            raise ValueError(f"Invalid header: {p}")
    fill = (a.noukb_n or 0) if name == "edu_noukb" else EDU.get(name,0)
    return dict(source=stamp(p), fill=fill, build=build, prep_sha=digest(PREP))


def prepare(a, name, readonly=False):
    info = inputs(a,name)
    base = a.out / "input"
    base.mkdir(exist_ok=True)
    ss, qc, meta = [base / (name+ext) for ext in (".sumstats.gz",".qc.tsv",".meta.json")]
    if meta.exists() and qc.exists() and ss.exists():
        prev = json.loads(meta.read_text())
        if prev == dict(info, result=stamp(ss)):
            return ss
    if readonly:
        raise ValueError(f"Missing or outdated input for {name}. Run prep first.")
    print(f"prepare {name} ...", flush=True)
    with tempfile.TemporaryDirectory(dir=base) as tmp:
        tmp = Path(tmp)
        subprocess.run(["bash", PREP, source(a,name), tmp/ss.name, tmp/qc.name,
                        str(info["fill"]), "0"], check=True)
        with (tmp/qc.name).open() as f:
            q = next(csv.DictReader(f, delimiter="\t"))
        if int(q["kept"]) < 100000 or int(q["bad_n"]) > int(q["read"])*.1:
            raise ValueError(f"{name}: insufficient valid variants or too many missing Ns: {q}")
        (tmp/ss.name).replace(ss)
        (tmp/qc.name).replace(qc)
        (tmp/meta.name).write_text(json.dumps(dict(info, result=stamp(ss)), indent=2))
        (tmp/meta.name).replace(meta)
    print("  kept", q["kept"], "N", q["n_min"], q["n_max"], flush=True)
    return ss


def resources(a):
    with MANIFEST.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rel = row["path"]
            if rel.endswith(".sif") and (a.runtime=="docker" or a.ref_only):
                continue
            path = a.sif if rel.endswith(".sif") else a.ref / Path(rel).name
            yield path, int(row["bytes"]), row["sha256"], SOURCE+rel


BLOCK = 8 * 1024 * 1024


def get_block(url, size, start, stop, block):
    # curl writes to a temporary file. Check the actual Content-Range before
    # appending anything, even if the server replied with 200 instead of 206.
    for i in range(10):
        offset = start + (block.stat().st_size if block.exists() else 0)
        if offset == stop:
            return block
        if offset > stop:
            raise ValueError(f"Oversize block: {block}")
        with tempfile.TemporaryDirectory() as tmp:
            body, headers = Path(tmp)/"data", Path(tmp)/"headers"
            result = subprocess.run([
                "curl","--http1.1","-fsSL","--connect-timeout","20","--max-time","240",
                "--speed-limit","4096","--speed-time","45","--max-filesize",str(stop-offset),
                "-r",f"{offset}-{stop-1}","-D",headers,"-o",body,"-w","%{http_code}",url
            ],capture_output=True,text=True)
            h = headers.read_text(errors="replace") if headers.exists() else ""
            ranges = re.findall(r"(?im)^content-range:\s*bytes (\d+)-(\d+)/(\d+)",h)
            n = body.stat().st_size if body.exists() else 0
            expected = (str(offset),str(stop-1),str(size))
            valid = (result.stdout=="206" and ranges and ranges[-1]==expected)
            if result.stdout=="200" and offset==0 and n==stop==size and not result.returncode:
                valid=True
            if valid and 0<n<=stop-offset and result.returncode in (0,18,28,56,92):
                with body.open("rb") as src, block.open("ab") as dst:
                    shutil.copyfileobj(src,dst,1024*1024)
                if offset+n==stop:
                    return block
            reason = result.stderr.strip() or f"invalid range {ranges[-1:]} ({n} bytes)"
            print(f"Retry {i+1}/10 {block.parent.name} at {offset}, HTTP {result.stdout}: {reason}",
                  flush=True)
        if i<9:
            time.sleep(min(2**i,45))
    raise ValueError(f"Download interrupted at {block}. Re-run fetch to resume.")


def download(p, size, sha, url, workers):
    part = Path(str(p)+".part")
    cache = Path(str(part)+".blocks")
    cache.mkdir(exist_ok=True)
    pos = part.stat().st_size if part.exists() else 0
    if pos>size:
        raise ValueError(f"Oversize download, inspect {part}")
    print(f"download {p.name} {pos/1e6:.1f}/{size/1e6:.1f} MB, HTTP/1.1",flush=True)
    pending = {}
    with ThreadPoolExecutor(max_workers=workers) as pool, part.open("ab") as dst:
        start = pos
        while start<size:
            stop = min(size,(start//BLOCK+1)*BLOCK)
            path = cache / f"{start}-{stop}"
            pending[start] = (stop,pool.submit(get_block,url,size,start,stop,path))
            start = stop
        progress, clock = pos, time.monotonic()
        try:
            for f in as_completed([entry[1] for entry in pending.values()]):
                f.result()
                while pos in pending and pending[pos][1].done():
                    stop, ready = pending.pop(pos)
                    path = ready.result()
                    if path.stat().st_size != stop-pos:
                        raise ValueError(f"Incomplete block: {path}")
                    with path.open("rb") as src:
                        shutil.copyfileobj(src,dst,1024*1024)
                    dst.flush()
                    pos = stop
                    path.unlink()
                if pos-progress >= 64*1024*1024 or time.monotonic()-clock>=30 or pos==size:
                    print(f"  {p.name}: {pos/1e6:.1f}/{size/1e6:.1f} MB contiguous",flush=True)
                    progress, clock = pos, time.monotonic()
        finally:
            for _,future in pending.values():
                future.cancel()
    if part.stat().st_size != size or digest(part) != sha:
        bad = Path(str(part)+".bad-"+str(time.time_ns()))
        part.rename(bad)
        raise ValueError(f"SHA256 mismatch, preserved as {bad}. Re-run fetch for a fresh copy.")
    part.replace(p)
    if not any(cache.iterdir()):
        cache.rmdir()
    print(f"SHA256 OK: {p.name}",flush=True)


def download_status(a):
    """Disk progress only. Ongoing curl requests are not yet durable blocks."""
    if a.runtime=="auto" and not any(shutil.which(t) for t in ("apptainer","singularity")) and shutil.which("docker"):
        a.runtime="docker"
    files = list(resources(a))
    total = sum(row[1] for row in files)
    complete = saved = 0
    for p,size,_,_ in files:
        if p.is_file() and p.stat().st_size == size:
            complete += 1
            saved += size
            continue
        part = Path(str(p)+".part")
        cache = Path(str(part)+".blocks")
        if not (part.exists() or cache.exists()):
            continue
        try:
            pos = part.stat().st_size if part.exists() else 0
            blocks = sum(f.stat().st_size for f in cache.glob("*-*") if int(f.name.split("-")[0])>=pos)
        except (FileNotFoundError,NotADirectoryError):
            continue  # File was just assembled.
        saved += min(size,pos+blocks)
        print(f"{p.name}: {(pos+blocks)/1e6:.1f}/{size/1e6:.1f} MB on disk ({blocks/1e6:.1f} MB in blocks)")
    print(f"{complete}/{len(files)} final files by size; {saved/1e9:.3f}/{total/1e9:.3f} GB saved "
          f"({saved/total:.1%}). Use check --verify for integrity.")
    log = a.out / "resume.log"
    if log.exists():
        print("Last resume.log line:", (log.read_text(errors="replace").splitlines() or [""])[-1])


def verify(a, fetch=False):
    missing = []
    files = list(resources(a))
    if fetch:
        # Verify a small real reference file before the larger transfers.
        files.sort(key=lambda r: r[0].name != REF+"22.bim")
    for p, size, sha, url in files:
        if not p.is_file() and fetch:
            p.parent.mkdir(parents=True, exist_ok=True)
            download(p,size,sha,url,a.workers)
        elif not p.is_file():
            missing.append(p)
        elif p.stat().st_size != size or ((fetch or a.verify) and digest(p) != sha):
            raise ValueError(f"Unexpected file (wrong release, truncated or Git LFS pointer): {p}")
    if missing:
        raise ValueError(f"{len(missing)} missing files, e.g. {missing[0]}. Run fetch first.")

def engine(a):
    name = a.runtime
    if name == "auto":
        name = next((x for x in ["apptainer","singularity","docker"] if shutil.which(x)), "")
    if not name or not shutil.which(name):
        raise ValueError("MiXeR needs Apptainer, Singularity or Docker in this Linux/WSL environment.")
    a.runtime = name
    if name == "docker":
        return ["docker","run","--rm","--user",f"{os.getuid()}:{os.getgid()}",
                "-e","HOME=/tmp","-e","MPLCONFIGDIR=/tmp/mpl","-e","MPLBACKEND=Agg",
                "-v",f"{a.out}:/work","-v",f"{a.ref}:/ref:ro","-w","/work",IMAGE,"python"]
    return [name,"exec","--cleanenv","--bind",f"{a.out}:/work,{a.ref}:/ref:ro",
            "--pwd","/work","--env","MPLBACKEND=Agg,MPLCONFIGDIR=/tmp/mpl",str(a.sif),"python"]


def finite(n):
    return isinstance(n, (float,int)) and math.isfinite(n)


def check_json(path, bi, combined=False, test=False):
    d = json.loads(path.read_text())
    if d["analysis"] != ("bivariate" if bi else "univariate"):
        raise ValueError(f"Incorrect analysis: {path}")
    for k in (["dice","rg","rho_beta","nc12@p9"] if bi else ["pi","h2","nc@p9"]):
        if not finite(d["ci"][k]["mean" if combined else "point_estimate"]):
            raise ValueError(f"Invalid {k} in {path}")
    if not combined:
        if not d.get("params") or not d.get("optimize"):
            raise ValueError(f"No fitted parameters in {path}")
        if d["options"].get("num_tag",0) <= 0 or d["options"].get("sum_weights",0) <= 0:
            raise ValueError(f"No usable reference markers in {path}")
    if test and not d.get("qqplot"):
        raise ValueError(f"No QQ data in {path}")
    return d


TEST_SLOT = threading.Semaphore(1)

def reusable(done, info, out):
    if not done.is_file() or not out.is_file():
        return False
    try:
        previous = json.loads(done.read_text())
    except json.JSONDecodeError:
        return False
    # Ignore only the thread count. Preserve the original record on disk.
    cmd = previous.get("cmd", [])
    if "--threads" in cmd and "--threads" in info["cmd"]:
        j = cmd.index("--threads") + 1
        if j < len(cmd) and str(cmd[j]).isdigit():
            cmd[j] = info["cmd"][info["cmd"].index("--threads")+1]
    return previous == dict(info, result=stamp(out))

def wait_memory(stage, stem):
    # Admission thresholds in GiB, not memory limits. Swap is excluded.
    minimum = {"fit1":12,"test1":28,"fit2":16,"test2":30}[stage]
    for attempt in range(61):
        mem = next(x for x in Path("/proc/meminfo").read_text().splitlines()
                   if x.startswith("MemAvailable:"))
        if int(mem.split()[1])/1048576 >= minimum:
            return
        print(f"WAIT {stem}: need {minimum} GiB available",flush=True)
        time.sleep(30)
    raise ValueError(f"{stem}: low available memory for 30 min; resume when free")

def run(a, args, stem, deps, check=None):
    """Store a completion stamp only after a valid output, including dependency mtimes."""
    cmd = a.engine + ["/tools/mixer/precimed/" + ("mixer.py" if args[0] in
                      ("fit1","fit2","test1","test2") else "mixer_figures.py")] + args
    prefix = a.out / stem
    prefix.parent.mkdir(parents=True,exist_ok=True)
    done = Path(str(prefix)+".ok")
    log = Path(str(prefix)+".console.log")
    out = Path(str(prefix)+(".json" if check else ".csv"))
    info = dict(cmd=cmd, tool=a.tool, deps=[stamp(a.out / f) for f in deps])
    if reusable(done,info,out):
        if check:
            check_json(out, *check)
        print("REUSE",stem,flush=True)
        return
    done.unlink(missing_ok=True)
    out.unlink(missing_ok=True)
    stage = args[0]
    with test_slot(a) if stage in ("test1","test2") else nullcontext():
        if stage in ("fit1","test1","fit2","test2"):
            wait_memory(stage,stem)
        print(time.strftime("%F %T"),"START",stem,flush=True)
        with log.open("w") as f:
            print(shlex.join(cmd),file=f,flush=True)
            status = subprocess.run(cmd,cwd=a.out,stdout=f,stderr=subprocess.STDOUT)
    if status.returncode or not out.is_file() or not out.stat().st_size or (
            not check and len(out.read_text().splitlines()) < 2):
        raise ValueError(f"Failed {stem}. Inspect {log}")
    if check:
        check_json(out, *check)
    tmp = done.with_suffix(".ok.tmp")
    tmp.write_text(json.dumps(dict(info,result=stamp(out))))
    tmp.replace(done)
    print(time.strftime("%F %T"),"DONE",stem,flush=True)


def model(a, x, y=None):
    bi = bool(y)
    name = x + ("_vs_"+y if bi else "")
    directory = "pilot" if a.step=="pilot" else "full"
    stem = directory+"/"+name+"/"+name
    def ss(t):
        return "input/"+t+".sumstats.gz"
    traits = ["--trait1-file",ss(x)]
    if bi:
        traits += ["--trait2-file",ss(y)]
    ref = "/ref/"+REF
    common = ["--ld-file",ref+"@.run4.ld","--bim-file",ref+"@.bim",
              "--threads",str(a.threads),"--exclude-ranges","chr6:26-34MB"] + traits
    reps = [a.rep] if a.rep else range(1, (1 if directory=="pilot" else NREP)+1)
    def replicate(i):
        fit = f"{stem}.fit.rep{i}"
        test = f"{stem}.test.rep{i}"
        extract = REF+f"prune_maf0p05_rand2M_r2p8.rep{i}.snps"
        deps = [ss(x), a.ref/extract]
        params = []
        if bi:
            deps.append(ss(y))
            for j,t in enumerate([x,y],1):
                path = f"{directory}/{t}/{t}.fit.rep{i}.json"
                params += [f"--trait{j}-params-file",path]
                deps.append(path)
        run(a, ["fit2" if bi else "fit1"] + common + ["--extract","/ref/"+extract]
            + params + ["--out",fit], fit, deps, (bi,False,False))
        # Use all eligible SNPs for testing. Only fit uses the random subset.
        run(a, ["test2" if bi else "test1"] + common +
            ["--load-params-file",fit+".json","--out",test], test,
            [fit+".json",ss(x)]+([ss(y)] if bi else []), (bi,False,True))
    jobs = 1 if bi or a.rep or directory=="pilot" else a.jobs
    if jobs == 1:
        for i in reps:
            replicate(i)
    else:
        # Stop scheduling on error. Allow active replicates to finish.
        from concurrent.futures import wait, FIRST_COMPLETED
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            pending = iter(reps)
            active = set()
            while True:
                while len(active)<jobs:
                    i = next(pending,None)
                    if i is None:
                        break
                    active.add(pool.submit(replicate,i))
                if not active:
                    break
                finished,active = wait(active,return_when=FIRST_COMPLETED)
                for task in finished:
                    task.result()
    if a.rep or directory=="pilot":
        return
    for stage in ["fit","test"]:
        base = stem+"."+stage
        run(a, ["combine","--json",base+".rep@.json","--rep2use","1-20","--out",base],
            base,[f"{base}.rep{i}.json" for i in reps],(bi,True,stage=="test"))
    opts = ["--statistic","mean","std","--ext","png","svg"]
    if bi:
        run(a, ["two","--json-fit",stem+".fit.json","--json-test",stem+".test.json",
                "--trait1",x,"--trait2",y,"--out",stem]+opts, stem,
            [stem+".fit.json",stem+".test.json"])
    else:
        for stage in ["fit","test"]:
            base = stem+"."+stage
            run(a, ["one","--json",base+".json","--trait1",x,"--out",base+".plot"]+opts,
                base+".plot", [base+".json"])

def read_fit(a, x, y=None):
    name = x + ("_vs_"+y if y else "")
    base = a.out / "full" / name / name
    p = Path(str(base)+".fit.json")
    if not p.exists():
        return None
    for stage in ("fit","test"):
        path = Path(str(base)+f".{stage}.json")
        done = path.with_suffix(".ok")
        if not done.is_file() or not path.is_file():
            return None
        state = json.loads(done.read_text())
        if state["result"] != stamp(path) or len(state["deps"]) != NREP:
            return None
        if hasattr(a, "tool") and state["tool"] != a.tool:
            return None
        for dep in state["deps"]:
            f = Path(dep[0])
            if not f.is_file() or stamp(f)!=dep or not f.with_suffix(".ok").is_file():
                return None
            rep = json.loads(f.with_suffix(".ok").read_text())
            if rep["result"]!=dep or any(not Path(z[0]).is_file() or stamp(Path(z[0]))!=z for z in rep["deps"]):
                return None
    return check_json(p, bool(y), True)


def summarize(a, x, y=None):
    d = read_fit(a,x,y)
    row = dict(trait1=x,trait2=y or "",label=DRINK.get(y or x,x),status="incomplete")
    if y:
        keys = "dice rg rho_beta rho_zero fraction_concordant_within_shared nc12@p9 nc1@p9 nc2@p9 nc1u@p9 nc2u@p9".split()
        criteria = "best_vs_min_AIC best_vs_max_AIC best_vs_min_BIC best_vs_max_BIC".split()
    else:
        keys = "h2 pi nc@p9 sig2_beta sig2_zero".split()
        criteria = "mixture_vs_inft_AIC mixture_vs_inft_BIC".split()
    for k in keys:
        for stat in ["mean","std"]:
            row[k+"_"+stat] = d["ci"].get(k,{}).get(stat) if d else None
    for k in criteria:
        row[k] = d["modelselection"].get(k) if d else None
    if y:
        v = row["fraction_concordant_within_shared_mean"]
        row["fraction_discordant_mean"] = 1-v if finite(v) else None
    if d:
        if any(not finite(row[k+"_mean"]) for k in keys):
            row["status"] = "missing_metric"
        elif not all(finite(row[k]) and row[k]>0 for k in criteria if k.endswith("_AIC")):
            row["status"] = "weak_or_missing_AIC"
        elif y and not (0 <= row["dice_mean"] <= 1 and abs(row["rg_mean"]) <= 1 and 0 <= v <= 1):
            row["status"] = "check_bounds"
        elif not y and not (0 < row["h2_mean"] <= 1 and 0 < row["pi_mean"] <= 1):
            row["status"] = "check_bounds"
        else:
            row["status"] = "pass_AIC_review_plots"
    return row


def report(a, run_bi=False):
    uni = [summarize(a,t) for t in a.traits]
    if not a.rep:
        table(a.out / "univariate.tsv", uni)
    valid = {r["trait1"] for r in uni if r["status"]=="pass_AIC_review_plots"}
    pairs = []
    for x in a.edu:
        for y in a.flt:
            ok = {x,y} <= valid
            if run_bi and ok:
                model(a,x,y)
            if a.rep:
                continue
            row = summarize(a,x,y)
            if not ok:
                row["status"]="blocked_by_univariate"
                if run_bi:
                    print("Skip",x,y,"inspect univariate.tsv")
            pairs.append(row)
    if not a.rep:
        table(a.out / "bivariate.tsv",pairs)
    if run_bi and any(r["status"]=="incomplete" for r in uni):
        raise ValueError("Missing or stale combined fit/test. Finish uni without --rep before bi.")


@contextmanager
def single_window(a):
    import fcntl
    with ExitStack() as stack:
        def acquire(name, shared=False):
            f = stack.enter_context((a.out/name).open("a"))
            try:
                fcntl.flock(f,(fcntl.LOCK_SH if shared else fcntl.LOCK_EX)|fcntl.LOCK_NB)
                return True
            except BlockingIOError:
                return False
        if not acquire("four.lock",shared=True):
            raise ValueError("Full MiXeR job active. Do not start a single window until it exits.")
        if not acquire(a.single+".lock"):
            raise ValueError(f"{a.single} already running")
        if not any(acquire(f"window{i}.lock") for i in range(3)):
            raise ValueError("All three MiXeR windows are busy. Retry when one finishes.")
        yield


@contextmanager
def test_slot(a):
    import fcntl
    with TEST_SLOT:
        if not a.single:
            yield
        else:
            with (a.out/"single_test.lock").open("a") as lock:
                print(a.single,"waiting for shared test slot",flush=True)
                fcntl.flock(lock,fcntl.LOCK_EX)
                yield


def check_running(a):
    # The old shell may have exited while an Apptainer child is still writing.
    for path in Path("/proc").glob("[0-9]*/cmdline"):
        try:
            args = path.read_bytes().split(bytes([0]))
        except OSError:
            continue
        if not any(x in args for x in (b"fit1",b"test1",b"fit2",b"test2")):
            continue
        if a.single and not any(b"full/"+a.single.encode()+b"/" in arg for arg in args):
            continue
        if any(os.fsencode(str(a.out)+":/work") in arg for arg in args):
            raise ValueError(f"MiXeR still running in {a.out} (PID {path.parent.name}). Wait for it to exit.")

def main():
    a = args_cli()
    with single_window(a) if a.single else nullcontext():
        execute(a)


def execute(a):
    if a.step in ("uni","bi","all","prep","pilot"):
        check_running(a)
    if a.step=="status":
        download_status(a)
        return
    if a.step=="fetch":
        import fcntl
        with (a.out / "fetch.lock").open("a") as lock:
            try:
                fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise ValueError("Another fetch is already running in this project.")
            verify(a,True)
        print("Downloaded and checksum verified")
        return
    if a.step=="report":
        report(a)
        return
    if a.step=="check":
        problems = []
        for t in a.traits:
            try:
                print(t,inputs(a,t)["source"][0])
            except (OSError, ValueError) as e:
                problems.append(str(e))
        try:
            a.engine=engine(a)
            print("Engine:",a.runtime)
        except ValueError as e:
            problems.append(str(e))
        try:
            verify(a)
        except ValueError as e:
            problems.append(str(e))
        if problems:
            raise ValueError("\n".join(problems))
        subprocess.run(a.engine+["/tools/mixer/precimed/mixer.py","fit1","--help"],
                       check=True,stdout=subprocess.DEVNULL)
        print("Ready")
        return
    if a.step!="prep":
        a.engine = engine(a)
        verify(a)
        a.tool = [VERSION, IMAGE if a.runtime=="docker" else stamp(a.sif),
                  [stamp(p) for p,_,_,_ in resources(a) if p.suffix in [".bim",".ld"]]]
    if a.step=="pilot":
        a.traits = [a.edu[0],a.flt[0]]
    qc = []
    for t in a.traits:
        ss = prepare(a,t,readonly=(a.step=="bi" or bool(a.rep)))
        with (ss.parent/(t+".qc.tsv")).open() as f:
            qc.append(dict(trait=t,label=DRINK.get(t,t),**next(csv.DictReader(f,delimiter="\t"))))
    if not a.rep and a.step!="pilot":
        if a.single:
            folder = a.out/"full"/a.single
            folder.mkdir(parents=True,exist_ok=True)
            table(folder/"input_qc.tsv",qc)
        else:
            table(a.out / "input_qc.tsv",qc)
    if a.step=="prep":
        print("Inputs ready:",a.out/"input_qc.tsv")
        return
    if a.step=="pilot":
        x,y = a.edu[0],a.flt[0]
        model(a,x)
        model(a,y)
        model(a,x,y)
        print("Pilot only: 1 replicate, no inference.")
        return
    if a.step in ("uni","all"):
        for t in a.traits:
            model(a,t)
    if a.single:
        row = summarize(a,a.single)
        table(folder/"univariate.tsv",[row])
        print(a.single,row["status"],folder/"univariate.tsv",flush=True)
        return
    if not a.rep or a.step=="bi":
        report(a,run_bi=a.step in ("bi","all"))


if __name__ == "__main__":
    try:
        main()
    except (OSError,ValueError,KeyError,subprocess.CalledProcessError) as exc:
        sys.exit(f"MiXeR: {exc}")
