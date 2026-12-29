# 共享位点、基因、MAGMA、deTS 和 Metascape | RStudio Source
if (Sys.getenv("FLT_WORKER") != "15_enrichment") {
  # 定位当前脚本所在的 scripts 目录，优先使用 Source 传入的文件名。
  .flt_scripts <- local({
    src <- unlist(lapply(rev(sys.frames()), function(e) e[["ofile"]]), use.names=FALSE)
    cli <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
    dirs <- c(dirname(c(src,cli,character())), getwd(), file.path(getwd(),"scripts"))
    ok <- dirs[file.exists(file.path(dirs,"00_run.R"))]
    if (!length(ok)) stop("请保存脚本并用 Source 运行，或先将工作目录设为 flt_edu。")
    normalizePath(ok[1], winslash="/", mustWork=TRUE)
  })
  source(file.path(.flt_scripts,"00_run.R"), local=TRUE, encoding="UTF-8")
  run_step("15_enrichment")
} else {

library(data.table)
library(ggplot2)
setDTthreads(3)
out="analysis/15_enrichment"
meta=file.path(out,"Metascape")
dir.create(meta,recursive=TRUE,showWarnings=FALSE)
save15=function(x,f) fwrite(x,file.path(out,paste0(f,".tsv")),sep="\t",na="NA")
revdir="analysis/09_integrate/review_1e5"
read9=function(f)fread(file.path(revdir,paste0(f,".tsv")))
mg=function(f)fread(paste0("analysis/11_magma/MAGMA_",f,".tsv"))[,pair:=sub("_PLACOplus.*","",job)]
summary9=read9("FUMA_summary")
pairs=summary9$pair
stopifnot(length(pairs)==6)
g=read9("FUMA_genes")[,.(pair,ensg,symbol,chr,start,end,GenomicLocus,minGwasP,posMapSNPs,eqtlMapSNPs,eqtlMapts)]
m=mg("gene")[,.(pair,ensg=item,label,CHR,START,STOP,P,Bonf_pair,BH_pair,Bonf_six_pairs)]
stopifnot(!anyDuplicated(g,by=c("pair","ensg")),!anyDuplicated(m,by=c("pair","ensg")))
u=merge(g,m,by=c("pair","ensg"),all=TRUE)
u[,':='(mapped=!is.na(GenomicLocus),sig=!is.na(Bonf_pair)&Bonf_pair<.05)]
u=u[mapped|sig]
u[is.na(symbol)|symbol=="",symbol:=label]
u[,MHC:=as.character(ifelse(is.na(chr),CHR,chr))=="6" & ifelse(is.na(start),START,start)<=34000000 & ifelse(is.na(end),STOP,end)>=25000000]
stopifnot(!anyNA(u$MHC))
u[,component:=sub("_.*","",pair)]
u[,both_drinks:=uniqueN(pair)==2,by=.(component,ensg)]
setnames(u,c("CHR","START","STOP"),c("MAGMA_chr","MAGMA_start","MAGMA_stop"))
save15(u,"candidate_evidence")
save15(u[mapped&sig],"FUMA_MAGMA_overlap")
save15(u[both_drinks&sig,.(drinks=sum(sig),pairs=paste(pair,collapse=";")),by=.(component,ensg,symbol)][drinks==2],"MAGMA_both_drinks")
sm=read9("SMR_pairs")
save15(merge(u,sm[both_heidi==TRUE & p<.05],by=c("pair","ensg"),suffixes=c("","_smr")),"SMR_nominal_support")
summary15=merge(summary9,u[,.(union_genes=.N,overlap=sum(mapped&sig),pos=sum(posMapSNPs>0,na.rm=T),eqtl=sum(eqtlMapSNPs>0,na.rm=T)),by=pair],by="pair",sort=FALSE)
save15(summary15,"summary")
leads=fread("analysis/09_integrate/lead_lava.tsv")[,pair:=sub("_PLACOplus.*","",job)]
loc=leads[order(P),.SD[1],by=.(pair,locus)]
stopifnot(nrow(loc)==sum(summary9$loci),sum(loc$P<5e-8)==sum(summary9$gws_loci))
risk=rbindlist(lapply(list.files("analysis/09_integrate/fuma_result","^params.config$",recursive=T,full.names=T),function(cfg){
 txt=readLines(cfg,warn=FALSE)
 id=trimws(sub("^[^=]+=","",grep("^gwasfile *=",txt,value=TRUE)))
 jobid=read9("lead_match_qc")[input==basename(id),job]
 if(length(jobid)!=1||as.numeric(sub("^[^=]+=","",grep("^leadP *=",txt,value=TRUE)))!=1e-5) return(NULL)
 fread(file.path(dirname(cfg),"GenomicRiskLoci.txt"))[,.(job=jobid,locus=GenomicLocus,start37=start,end37=end,nLeadSNPs,nIndSigSNPs)]
}))
loc=merge(loc,risk,by=c("job","locus"),all.x=T)
stopifnot(!anyNA(loc$start37),nrow(loc)==sum(summary9$loci))
save15(loc,"loci")
save15(loc[P<5e-8],"loci_5e8")
lst=list()
for(i in seq_along(pairs)){
 ids=sort(unique(u[pair==pairs[i],ensg]))
 stopifnot(all(grepl("^ENSG[0-9]+$",ids)))
 key=paste0("L",i)
 lst[[key]]=ids
 writeLines(ids,file.path(meta,paste0(key,".txt")))
 dir.create(file.path(meta,key),showWarnings=FALSE)
}
save15(data.table(list_id=names(lst),pair=pairs,n=lengths(lst)),"Metascape/key")
fwrite(as.data.table(lapply(lst,function(x)x[seq_len(max(lengths(lst)))])),file.path(meta,"six_lists.csv"),na="")
ref=new.env()
data("GTEx_t_score",package="deTS",envir=ref)
data("ENCODE_z_score",package="deTS",envir=ref)
refs=list(GTEx=ref$GTEx_t_score,ENCODE=ref$ENCODE_z_score)
run_dets=function(input)rbindlist(lapply(names(refs),function(panel){
 s=refs[[panel]]
 sp=lapply(seq_len(ncol(s)),function(i)rownames(s)[which(s[,i]>quantile(s[,i],.95,na.rm=T))])
 rbindlist(lapply(pairs,function(k){
  q=unique(na.omit(input[pair==k,symbol]))
  matched=intersect(q,rownames(s))
  stopifnot(length(matched)>=20)
  p=deTS::tsea.analysis(q,s,ratio=.05,p.adjust.method="none")[,1]
  h=lapply(sp,intersect,y=matched)
  check=phyper(lengths(h)-1,lengths(sp),nrow(s)-lengths(sp),length(matched),lower.tail=FALSE)
  stopifnot(max(abs(p-check))<1e-10)
  data.table(pair=k,panel=panel,tissue=colnames(s),genes=length(q),matched=length(matched),hits=lengths(h),fold=lengths(h)/length(matched)*nrow(s)/lengths(sp),P=as.numeric(p),BH_pair=p.adjust(p,"BH"),symbols=vapply(h,paste,"",collapse=";"))
 }))
}))
sens=run_dets(u[MHC==FALSE])
sens[,BH_six:=p.adjust(P,"BH"),by=panel]
save15(sens,"deTS_exclude_extended_MHC")
dets=run_dets(u)
dets[,BH_six:=p.adjust(P,"BH"),by=panel]
save15(dets[order(panel,pair,P)],"deTS_all")
save15(dets[BH_pair<.05][order(P)],"deTS_BH")
print(dets[,.(matched=matched[1],BH=sum(BH_pair<.05),six=sum(BH_six<.05),top=tissue[which.min(P)],p=min(P)),by=.(panel,pair)])
for(f in c("set","specific","general"))save15(mg(f)[Bonf_pair<.05],paste0("MAGMA_",f))

# Native Metascape import. Each single-list job has a separate cluster universe.
native=list()
for(key in names(lst)){
 files=list.files(file.path(meta,key),pattern="^_FINAL_GO[.]csv$",recursive=T,full.names=T)
 if(!length(files)) next
 stopifnot(length(files)==1)
 z=fread(files,check.names=FALSE)
 if("GROUP_ID"%in%names(z))setnames(z,"GROUP_ID","GroupID")
 stopifnot(all(c("Description","GroupID","Log(q-value)","LogP","Enrichment")%in%names(z)))
 z[,':='(native_q=10^get("Log(q-value)"),pair=pairs[match(key,names(lst))])]
 stopifnot(all(is.finite(z$native_q)&z$native_q<=1))
 native[[key]]=z
}
if(length(native)){
 z=rbindlist(native,fill=T)
 save15(z,"Metascape/all")
 save15(z[native_q<.05][order(LogP),.SD[1],by=.(pair,GroupID)],"Metascape/representatives")
}
writeLines(paste(names(lst),ifelse(names(lst)%in%names(native),"imported","pending")),file.path(meta,"status.txt"))
# Compact cross-pair panels. Show the same rows for every comparison.
plot15=function(d,ttl,subt,cap=10){
 d=copy(d)
 lv=d[,.(minp=min(P)),by=label][order(minp),label]
 d[,':='(axis=factor(gsub("_"," ",pair),levels=gsub("_"," ",pairs)),term=factor(label,levels=rev(lv)))]
 ggplot(d,aes(axis,term))+geom_tile(aes(fill=pmin(cap,-log10(pmax(P,1e-300)))),color="white",linewidth=.9)+
 geom_text(aes(label=mark,color=-log10(P)>cap*.52),size=4.8,fontface="bold")+scale_color_manual(values=c("#163044","white"),guide="none")+
 scale_fill_gradientn(colours=c("#f0f5f6","#a8deda","#288a97","#203c60"),limits=c(0,cap),name="-log10 P")+
 scale_y_discrete(labels=function(x)gsub("_"," ",x))+
 labs(title=ttl,subtitle=subt,x=NULL,y=NULL,caption=paste("Colour capped at",cap,"  |  EA = education   /   Coffee and tea = unsweetened preference"))+
 theme_minimal(base_size=11)+theme(panel.grid=element_blank(),axis.text=element_text(color="#17344a"),axis.text.x=element_text(angle=23,hjust=1),plot.title=element_text(size=18,face="bold"),plot.margin=margin(20,24,14,16),legend.position="right")
}
pdf(file.path(out,"enrichment.pdf"),width=13,height=8)
print(ggplot(loc,aes(CHR+BP37/270000000-.5,-log10(P)))+
 geom_hline(yintercept=-log10(5e-8),colour="#c35d32",linetype=2)+
 geom_point(aes(colour=P<5e-8),size=2.2,alpha=.85)+scale_color_manual(values=c("#839daf","#b44827"),guide="none")+
 facet_grid(factor(pair,levels=pairs)~.,scales="free_y")+scale_x_continuous(breaks=1:22)+
 labs(x="Chromosome (GRCh37)",y="-log10 PLACO+ P",title="Shared loci for unsweetened drink preferences and education",
 subtitle="One lead SNP per FUMA locus at P < 1e-5. Orange points pass P < 5e-8. Vertical scales vary across panels.")+
 theme_minimal(base_size=11)+theme(strip.text.y=element_text(angle=0),panel.grid.minor=element_blank(),plot.title=element_text(face="bold",size=17)))
for(cat in c("set","specific","gene")){
 a=mg(cat)
 if(cat=="gene") a=a[item%in%u[mapped & sig,ensg]]
 a[,mark:=ifelse(Bonf_six_pairs<.05,"**",ifelse(Bonf_pair<.05,"*",""))]
 sel=a[Bonf_pair<.05,.(best=min(P)),by=label][order(best),head(label,20)]
 a=a[label%in%sel]
 if(cat=="set")a[,label:=tolower(sub("^[A-Z]+_","",label))]
 print(plot15(a,switch(cat,set="MAGMA  /  Gene sets",specific="MAGMA  /  GTEx v8 tissues",gene="MAGMA  /  Top genes with FUMA mapping evidence"),"Up to 20 terms ranked by minimum P.   * Bonferroni within pair   ** Bonferroni across six pairs.   Blank cell = unavailable.",if(cat=="specific")16 else 9))
}
for(pn in names(refs)){
 a=dets[panel==pn,.(pair,label=tissue,P,mark=ifelse(BH_six<.05,"**",ifelse(BH_pair<.05,"*","")))]
 top=a[,.(best=min(P)),by=label][order(best),head(label,18)]
 print(plot15(a[label%in%top],paste("deTS  /",pn),"Top 18 tissues ranked by minimum P.   * BH within pair   ** BH across six pairs.   Candidate lists include FUMA or MAGMA genes.",5))
}
dev.off()


}

