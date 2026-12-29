"""Prepare job list, check six returned FUMA runs and match GRCh37 lead positions."""
import csv,sys,gzip,math
LEAD_TAG="1e-5"
LEAD_P=float(LEAD_TAG)
from pathlib import Path
root=Path(__file__).resolve().parents[2]/'analysis'
def read(path,sep='\t'):
 with path.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter=sep))
def write(name,rows):
 name.parent.mkdir(parents=True,exist_ok=True)
 with name.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]),delimiter='\t')
  w.writeheader();w.writerows(rows)
def jobs():
 for key,y in [('EA','edu'),('Cog','cog'),('NonCog','noncog')]:
  folder=root/'07_placo'
  if y!='edu':folder/=y
  for drink,x,n in [('Coffee','G741',158240),('Tea','G858',158072)]:
   yield f'{key}_{drink}_PLACOplus_{LEAD_TAG}',y,x,n,folder/'PLACOplus/full'/f'{y}__{x}'
def upload():
 out=root/"08_export"
 rows=[]
 def add(kind,title,path,n,magma):
  path=Path(path)
  with gzip.open(path,'rt') as f:
   header=f.readline().split()
   assert header==(['SNP','A1','A2','freq','b','se','p','n'] if kind=='SMR' else ['SNP','P']),path
  rows.append(dict(job=title,service=kind,input=str(path),N=n,perform_MAGMA=magma))
 for title,y,x,n,p in jobs():add('FUMA_PLACOplus',title,str(p)+'_FUMA.txt.gz',n,'YES')
 for x in ('edu','cog','noncog','G741','G858'):
  add('SMR',x,root/'08_export/SMR_input'/(x+('_1000G_EUR_proxy' if x in ['cog','noncog'] else '')+'.txt.gz'),'','')
 assert len(rows)==11
 for folder in (root/"09_integrate/fuma_result",root/"09_integrate/smr_result"):
  folder.mkdir(parents=True,exist_ok=True)
 write(out/'upload.tsv',rows)
def summarize():
 rows=[]
 for title,y,x,n,p in jobs():
  r=read(Path(str(p)+'_summary.tsv'))[0]
  assert r['pilot']=='FALSE' and r['method']=='PLACOplus' and r['trait1']==y and r['trait2']==x
  g=read(Path(str(p)+'_gws.tsv'))
  assert len(g)==int(r['n_gws'])
  rows.append(dict(job=title,tested=r['n_tested'],p1e5=r['n_suggestive'],p5e8=len(g),strict6=sum(float(j['P_PLACO'])<5e-8/6 for j in g)))
 write(root/'07_placo/PLACO_six.tsv',rows)
def returned_jobs():
 # Use FUMA metadata, not the download folder name, to identify each input.
 folder=root/'09_integrate/fuma_result'
 found={}
 for cfgfile in sorted(folder.rglob('params.config')):
  cfg={}
  for line in cfgfile.read_text(encoding='utf-8-sig').splitlines():
   k,sep,v=line.partition('=')
   if sep:cfg[k.strip()]=v.strip()
  filename=Path(cfg.get('gwasfile','')).name
  if not filename:continue
  if float(cfg.get('leadP','nan'))!=LEAD_P:continue
  found.setdefault(filename,[]).append((cfgfile.parent,cfg))
 selected=[]
 for title,y,x,n,p in jobs():
  name=p.name+'_FUMA.txt.gz'
  choices=found.get(name,[])
  if len(choices)!=1:
   raise ValueError(f'{title}: expected one leadP={LEAD_TAG} result for {name} under {folder}, found {len(choices)}: {[str(d) for d,c in choices]}')
  d,cfg=choices[0]
  if cfg.get('pop')!='EUR' or cfg.get('snp2genegrch38','0')!='0':
   raise ValueError(f'{d}: expected EUR and GRCh37 FUMA coordinates')
  for f in ('leadSNPs.txt','IndSigSNPs.txt','GenomicRiskLoci.txt','genes.txt'):
   if not (d/f).is_file():raise FileNotFoundError(d/f)
  selected.append((title,y,x,p,d,cfg))
 keys=['leadP','gwasP','r2','r2_2','pop','MAF','mergeDist','exMHC','MHCopt','extMHC','posMapWindowSize','eqtlMaptss','eqtlMapSig','ciMap']
 for title,y,x,p,d,cfg in selected:
  diff=[k for k in keys if cfg[k]!=selected[0][-1][k]]
  if diff:raise ValueError(f'{title}: FUMA settings differ from {selected[0][0]}: {diff}')
 return selected

def match():
 out=root/"09_integrate"
 path=root/'03_lava/full/all_loci.csv'
 lava=read(path,',') if path.is_file() else []
 if not lava:print("No LAVA results. Run 09_integrate again after 03_lava to add local correlations.")
 rows=[];audit=[]
 for title,y,x,p,d,cfg in returned_jobs():
  candidates=read(Path(str(p)+'_hits.tsv'))
  g={r['SNP']:r for r in candidates}
  if len(g)!=len(candidates):raise ValueError(f'{title}: duplicate SNP in PLACO+ hits')
  leads=read(d/'leadSNPs.txt')
  for l in leads:
   snp=l['rsID']
   if snp not in g:raise ValueError(f'{title}: {snp} missing from {p}_hits.tsv')
   r=g[snp];pv=float(r['P_PLACO'])
   if not (0<pv<LEAD_P and math.isclose(float(l['p']),pv,rel_tol=.001) and l['chr']==r['CHR']):
    raise ValueError(f"{title}: {snp} FUMA chr/P {l['chr']}/{l['p']} differs from PLACO+ {r['CHR']}/{pv}")
   hits=[v for v in lava if v['component']==y and v['trait']==x and v['CHR']==l['chr'] and int(v['START'])<=int(l['pos'])<=int(v['STOP'])]
   assert len(hits)<=1
   h=hits[0] if hits else dict(status='not_matched' if lava else 'not_available')
   rows.append(dict(job=title,locus=l['GenomicLocus'],SNP=snp,CHR=l['chr'],BP37=l['pos'],BP38=r['POS'],EA=r['EA'],NEA=r['NEA'],P=r['P_PLACO'],leadP=LEAD_TAG,pass_5e8=pv<5e-8,pass_strict6=pv<5e-8/6,direction=r['direction'],extended_MHC=l['chr']=='6' and 25000000<=int(l['pos'])<=34000000,**{k:h.get(k,'') for k in ['LOC','status','rho','p_bonf','q_bh']}))
  audit.append(dict(job=title,folder=str(d),input=cfg['gwasfile'],leadP=LEAD_TAG,matched=len(leads),lead_5e8=sum(float(g[l['rsID']]['P_PLACO'])<5e-8 for l in leads)))
 if not rows:raise ValueError("No lead SNPs in six FUMA jobs")
 write(out/'lead_lava.tsv',rows)
 write(out/'review_1e5'/'lead_match_qc.tsv',audit)
if __name__=='__main__':{'manifest':upload,'placo':summarize,'match':match}[sys.argv[1]]()
