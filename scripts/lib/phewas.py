"""WSL. Local lead-rsID screen; no external API. GRCh38 tabix positions."""
from pathlib import Path
import csv,subprocess,gzip,math
from portal import root,read
out=root/'10_phewas';out.mkdir(exist_ok=True)
leads={}
for r in read(root/'09_integrate/lead_lava.tsv'):
 key=r['SNP']
 if key in leads:
  assert (r['CHR'],r['BP38'])==(leads[key]['CHR'],leads[key]['BP38'])
 else:leads[key]=r
queries=[f"{r['CHR']}:{r['BP38']}-{r['BP38']}" for r in leads.values()]
assert queries
rows=[]
for group in ['flt','ses','ocean','brain','covs']:
 for f in sorted(Path(root.parents[2],'data/gwas',group,'common').glob('*/gwas/*.gz')):
  if f.name!=f.parent.parent.name+'.gz':continue
  gr=Path(str(f)+'.grch')
  if not gr.exists() or gr.read_text().strip()!='38' or not Path(str(f)+'.tbi').exists():
   print('Skipped, no GRCh38 tabix',f);continue
  with gzip.open(f,'rt') as h:cols=h.readline().split()
  if not set('SNP EA NEA BETA SE P'.split())<=set(cols):continue
  hits={}
  for line in subprocess.check_output(['tabix',str(f),*queries],text=True).splitlines():
   t=dict(zip(cols,line.split()))
   if t['SNP'] in leads:hits.setdefault(t['SNP'],[]).append(t)
  for snp,l in leads.items():
   matches=hits.get(snp,[])
   r=dict(SNP=snp,EA=l['EA'],NEA=l['NEA'],group=group,trait=f.stem,status='absent' if not matches else 'duplicate',beta='',se='',p='',BH='',bonf='')
   rows.append(r)
   if len(matches)!=1:continue
   t=matches[0];a=l['EA']+l['NEA'];b=t['EA']+t['NEA']
   c=a.translate(str.maketrans('ACGT','TGCA'))
   if b not in (a,c,a[::-1],c[::-1]):r['status']='mismatch';continue
   try:beta,se,p=map(float,[t['BETA'],t['SE'],t['P']])
   except ValueError:r['status']='invalid';continue
   if not (math.isfinite(beta) and math.isfinite(se) and se>0 and 0<=p<=1):r['status']='invalid';continue
   r.update(status='ok',beta=beta if b in (a,c) else -beta,se=se,p=p)
ok=sorted([r for r in rows if r['status']=='ok'],key=lambda r:r['p'])
assert ok
q=1
for i,r in reversed(list(enumerate(ok,1))):
 q=min(q,len(ok)*r['p']/i);r.update(BH=q,bonf=min(1,len(ok)*r['p']))
with (out/'lead_associations.tsv').open('w',newline='') as h:
 w=csv.DictWriter(h,list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
print(len(leads),len(ok),len(rows))
