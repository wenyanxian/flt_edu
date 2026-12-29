from pathlib import Path
from portal import returned_jobs, LEAD_TAG
import csv, itertools, collections, math
base=Path(__file__).resolve().parents[2]/'analysis'
out=base/'09_integrate'/'review_1e5'
jobs=returned_jobs()
out.mkdir(parents=True,exist_ok=True)
def read(f):
 with f.open(encoding='utf-8-sig') as h:return list(csv.DictReader(h,delimiter='\t'))
def read_smr(path):
 # SMR exports use either index or Gene for the symbol. Preserve the index schema.
 rows=read(path)
 for line,r in enumerate(rows,2):
  if None in r or not ('index' in r or 'Gene' in r):
   raise ValueError(f'{path}:{line}: malformed SMR row or missing gene symbol column')
  symbol=(r.pop('Gene','') or '').strip()
  index=(r.get('index') or '').strip()
  if symbol and index and symbol!=index:
   raise ValueError(f'{path}:{line}: conflicting Gene and index values')
  r['index']=index or symbol
 return rows

def save(name,rows):
 target=out/(name+'.tsv')
 tmp=target.with_suffix('.tsv.tmp')
 if rows:
  fields=list(dict.fromkeys(k for row in rows for k in row))
  with tmp.open('w',newline='',encoding='utf-8-sig') as h:
   w=csv.DictWriter(h,fieldnames=fields,delimiter='\t')
   w.writeheader();w.writerows(rows)
 else:
  tmp.write_text('No records\n',encoding='utf-8')
 tmp.replace(target)
def bh(rows):
 q=1
 for i,r in reversed(list(enumerate(sorted(rows,key=lambda x:x['p']),1))):
  q=min(q,r['p']*len(rows)/i);r['q']=q
def count(rows):return len({r['gene_id'] for r in rows})
sm={};summary=[];hits=[]
for key,file in [('EA','edu'),('Cog','cog'),('NonCog','non-cog'),('Coffee','G741'),('Tea','G858')]:
 rows=read_smr(base/'09_integrate/smr_result'/(file+'_eSMR.merged.tsv'))
 for r in rows:
  if r['p_HEIDI'].strip().upper() in ('NA','NAN','.','-',''):r['p_HEIDI']=''
  r.update(p=float(r['p_SMR']),ok=float(r['p_HEIDI'] or 'nan')>=.05)
  assert 0<=r['p']<=1
 bh(rows)
 sm[key]={(r['gene_id'],r['qtl_name'],r['probeID']):r for r in rows}
 assert len(sm[key])==len(rows)
 for tissue in ['ALL']+sorted(set(r['qtl_name'] for r in rows)):
  sub=[r for r in rows if tissue=='ALL' or r['qtl_name']==tissue]
  good=[r for r in sub if r['q']<.05 and r['ok']]
  summary.append(dict(trait=key,source=tissue,tests=len(sub),genes=count(sub),missing_heidi=sum(not r['p_HEIDI'] for r in sub),BH_HEIDI_genes=count(good),Bonf_HEIDI_genes=count(r for r in sub if r['ok'] and r['p']<.05/len(rows))))
  if tissue=='ALL':
   print(summary[-1]);hits.extend(dict(trait=key,**r) for r in good)
save('SMR_summary',summary);save('SMR_hits',hits)
stats=[];mapped={};regions={};matched=[];mag=[];allgenes=[];pooled=[]
for title,y,x,prefix,d,conf in jobs:
 a,b=title.split('_')[:2];k=a+'_'+b
 g=read(d/'genes.txt');m=mapped[k]={r['ensg']:r for r in g}
 allgenes.extend(dict(pair=k,**r) for r in g)
 loc=regions[k]=read(d/'GenomicRiskLoci.txt')
 s=dict(pair=k,leadP=LEAD_TAG,gws_loci=sum(float(r['p'])<5e-8 for r in loc),ind=len(read(d/'IndSigSNPs.txt')),lead=len(read(d/'leadSNPs.txt')),loci=len(loc),strict_loci=sum(float(r['p'])<(5e-8/6) for r in loc),genes=len(m),brain_eqtl=sum('Brain_' in r['eqtlMapts'] for r in g))
 for label,pattern in [('gene','magma.genes.out'),('pathway','magma.gsa.out'),('tissue','magma_exp*ts_avg*.out'),('general','magma_exp*ts_general*.out')]:
  if not list(d.glob(pattern)):
   s['MAGMA_'+label]='NA';continue
  lines=[x.split() for x in next(d.glob(pattern)).read_text().splitlines() if x.strip() and not x.startswith('#')]
  idx=lines[0].index('P');v=sorted((float(x[idx]),x[-1] if label=='gene' else ' '.join(x[idx+1:]) or x[0]) for x in lines[1:] if x[idx]!='NA')
  sig=[(p,n) for p,n in v if p<.05/len(v)]
  s['MAGMA_'+label]=len(sig)
  for p,n in sig or v[:1]:mag.append(dict(pair=k,category=label,item=n,p=p,tests=len(v),bonferroni=p<.05/len(v)))
 both=[]
 for t in sm[a].keys()&sm[b].keys():
  l,r=sm[a][t],sm[b][t]
  both.append(dict(pair=k,gene=l['index'],ensg=t[0],source=t[1],probe=t[2],mapped=t[0] in m,locus=m.get(t[0],{}).get('GenomicLocus',''),snp1=l['topSNP'],snp2=r['topSNP'],beta1=l['b_SMR'],beta2=r['b_SMR'],p1=l['p'],p2=r['p'],q1=l['q'],q2=r['q'],heidi1=l['p_HEIDI'],heidi2=r['p_HEIDI'],both_heidi=l['ok'] and r['ok'],p=max(l['p'],r['p'])))
 pooled.extend(both);bh(both);both.sort(key=lambda x:(x['p'],x['probe'],x['source']))
 for tag,crit in [('BH',lambda x:max(x['q1'],x['q2'])<.05),('nominal',lambda x:x['p']<.05)]:
  u=[x for x in both if x['both_heidi'] and crit(x)]
  s[tag+'_shared']=len(set(x['ensg'] for x in u));s[tag+'_mapped']=len(set(x['ensg'] for x in u if x['mapped']))
  if tag=='BH' or s['nominal_mapped']<15:print(k,tag,[(x['gene'],x['source'],round(x['p'],6),x['mapped']) for x in u if x['mapped'] or tag=='BH'][:15])
 s['joint_BH']=sum(x['q']<.05 and x['both_heidi'] for x in both)
 stats.append(s);print(s)
 matched.extend(x for x in both if x['mapped'] or x['p']<.05)
for x in pooled: x['q_pair']=x.pop('q')
bh(pooled)
for x in pooled: x['q_all_pairs']=x.pop('q')
print('pooled',len(pooled),sorted(x['q_all_pairs'] for x in pooled)[:3])
save('FUMA_summary',stats);save('FUMA_genes',allgenes);save('MAGMA_exploratory',mag);save('SMR_pairs',matched)
over=[]
for a,b in itertools.combinations(mapped,2):
 common=mapped[a].keys()&mapped[b].keys()
 print(a,b,sorted(mapped[a][i]['symbol'] for i in common))
 for x,y in itertools.product(regions[a],regions[b]):
  if x['chr']==y['chr'] and max(int(x['start']),int(y['start']))<=min(int(x['end']),int(y['end'])):
   over.append(dict(pair1=a,pair2=b,chr=x['chr'],lead1=x['rsID'],lead2=y['rsID'],start=max(int(x['start']),int(y['start'])),end=min(int(x['end']),int(y['end']))))
print(over);save('region_overlap',over)

cross=[]
for a in ('EA','Cog','NonCog'):
 u,v=mapped[a+'_Coffee'],mapped[a+'_Tea']
 for i in sorted(u.keys()&v.keys()):
  x,y=u[i],v[i]
  cross.append(dict(component=a,symbol=x['symbol'],ensg=i,chr=x['chr'],coffee_locus=x['GenomicLocus'],tea_locus=y['GenomicLocus'],extended_MHC_gene=x['chr']=='6' and 25000000<=int(x['start'])<=34000000))
save('cross_drink_genes',cross)
print(collections.Counter((x['component'],x['extended_MHC_gene']) for x in cross))
