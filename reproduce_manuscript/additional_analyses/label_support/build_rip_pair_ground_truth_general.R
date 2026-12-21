#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(edgeR)})
args <- commandArgs(trailingOnly=TRUE)
getarg <- function(flag) { i<-match(flag,args); if(is.na(i)||i==length(args)) stop('Missing ',flag); args[[i+1]] }
counts_path<-getarg('--counts'); meta_path<-getarg('--metadata'); out_path<-getarg('--out')
control_label<-getarg('--control'); case_label<-getarg('--case'); input_label<-getarg('--input-assay'); ip_label<-getarg('--ip-assay')
fc<-read.delim(counts_path,check.names=FALSE,comment.char='#',stringsAsFactors=FALSE)
meta<-read.delim(meta_path,check.names=FALSE,stringsAsFactors=FALSE)
req<-c('sample_id','condition','assay','bio_rep','bam_path'); miss<-setdiff(req,names(meta));if(length(miss))stop('metadata missing: ',paste(miss,collapse=','))
count_cols<-setdiff(names(fc),c('Geneid','Chr','Start','End','Strand','Length'))
clean<-function(x){x<-basename(x);sub('\\.bam$','',x)}
sel<-character(nrow(meta))
for(i in seq_len(nrow(meta))){ hits<-which(clean(count_cols)==clean(meta$bam_path[i]) | clean(count_cols)==clean(meta$sample_id[i])); if(length(hits)!=1) stop('Could not match ',meta$sample_id[i],' to featureCounts columns; hits=',length(hits)); sel[i]<-count_cols[hits] }
counts<-as.matrix(fc[,sel,drop=FALSE]);storage.mode(counts)<-'numeric';rownames(counts)<-fc$Geneid;colnames(counts)<-meta$sample_id
# Duplicate GeneIDs are normally already aggregated by featureCounts; aggregate defensively.
if(anyDuplicated(rownames(counts))) counts<-rowsum(counts,group=rownames(counts))
keep_cond<-meta$condition %in% c(control_label,case_label) & meta$assay %in% c(input_label,ip_label)
meta<-meta[keep_cond,,drop=FALSE];counts<-counts[,meta$sample_id,drop=FALSE]
if(ncol(counts)<4)stop('Need at least four libraries (control/case x input/IP)')
meta$condition_std<-ifelse(meta$condition==case_label,'case','control');meta$assay_std<-ifelse(meta$assay==ip_label,'ip','input')
meta$group<-factor(paste(meta$condition_std,meta$assay_std,sep='_'),levels=c('control_input','control_ip','case_input','case_ip'))
if(any(table(meta$group)==0))stop('Every condition/assay group must have at least one library: ',paste(names(table(meta$group)),table(meta$group),collapse=';'))
y<-DGEList(counts=counts); keep<-filterByExpr(y,group=meta$group,min.count=2); if(sum(keep)<2) keep<-rowSums(counts)>=2
y<-y[keep,,keep.lib.sizes=FALSE];y<-calcNormFactors(y);design<-model.matrix(~0+meta$group);colnames(design)<-levels(meta$group)
contr<-makeContrasts(case_enrich=case_ip-case_input,control_enrich=control_ip-control_input,interaction=(case_ip-case_input)-(control_ip-control_input),levels=design)
fit_ok<-TRUE
fit<-tryCatch({ y<-estimateDisp(y,design,robust=TRUE); glmQLFit(y,design,robust=TRUE) },error=function(e){message('[WARN] dispersion estimation failed; using fixed dispersion 0.04: ',conditionMessage(e));fit_ok<<-FALSE;glmFit(y,design,dispersion=0.04)})
testone<-function(v){if(fit_ok)topTags(glmQLFTest(fit,contrast=v),n=Inf,sort.by='none')$table else topTags(glmLRT(fit,contrast=v),n=Inf,sort.by='none')$table}
ce<-testone(contr[,'case_enrich']);co<-testone(contr[,'control_enrich']);it<-testone(contr[,'interaction'])
all_ids<-rownames(counts);res<-data.frame(pair_id=all_ids,case_enrichment_logFC=NA_real_,case_enrichment_FDR=NA_real_,control_enrichment_logFC=NA_real_,control_enrichment_FDR=NA_real_,interaction_logFC=NA_real_,interaction_FDR=NA_real_,max_CPM=NA_real_)
put<-function(tab,prefix){m<-match(rownames(tab),res$pair_id);res[[paste0(prefix,'_logFC')]][m]<<-tab$logFC;res[[paste0(prefix,'_FDR')]][m]<<-tab$FDR}
put(ce,'case_enrichment');put(co,'control_enrichment');put(it,'interaction')
cpmx<-cpm(y,normalized.lib.sizes=TRUE);res$max_CPM[match(rownames(cpmx),res$pair_id)]<-apply(cpmx,1,max)
pos<-with(res,!is.na(case_enrichment_FDR)&case_enrichment_FDR<=0.05&case_enrichment_logFC>=1&!is.na(interaction_logFC)&interaction_logFC>=0.5&interaction_FDR<=0.20)
neg<-with(res,!pos&max_CPM>=1&!is.na(case_enrichment_logFC)&case_enrichment_logFC<=0&!is.na(interaction_logFC)&interaction_logFC<=0&case_enrichment_FDR>=0.20)
res$label<-NA_real_;res$label[pos]<-1;res$label[neg]<-0
res$label_class<-ifelse(res$label==1,'positive',ifelse(res$label==0,'confident_negative','unlabeled'))
res$group_id<-res$pair_id
res$label_rule<-'fixed_assay_rule_v5_case_IP_vs_input_plus_case_minus_control_interaction'
dir.create(dirname(out_path),recursive=TRUE,showWarnings=FALSE);write.table(res,out_path,sep='\t',quote=FALSE,row.names=FALSE,na='')
message('[OK] labels: positive=',sum(res$label==1,na.rm=TRUE),' negative=',sum(res$label==0,na.rm=TRUE),' unlabeled=',sum(is.na(res$label)))
