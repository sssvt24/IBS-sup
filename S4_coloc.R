if(.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE","Chinese_China.utf8"))
# Rscript --vanilla S4_coloc.R [genetics_dir] [output_dir]
suppressPackageStartupMessages({library(data.table);library(coloc)})
setDTthreads(2); options(warn=1)
args <- commandArgs(trailingOnly=TRUE)
script <- grep("^--file=",commandArgs(FALSE),value=TRUE)
base <- if(length(script)) dirname(normalizePath(sub("^--file=","",script[1]))) else getwd()
src <- if(length(args)) args[1] else file.path(base,"input")
if(!length(args) && !file.exists(file.path(src,"finngen_selected.csv"))){
  src <- file.path(base,"..","..","..","..","\u8fd4\u4fee","\u975e\u52a8\u7269\u5206\u6790\u590d\u6838_20261110","03_results","genetics")
}
dest <- if(length(args)>=2) args[2] else file.path(base,"results")
stopifnot(file.exists(file.path(src,"finngen_selected.csv")))
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
genes <- data.frame(gene=c("BID","FABP5","HGF","HPGDS","SAMD9L"),
  chr=c(22,8,7,4,7),start=c(17734138,81280536,81699010,94298535,93130056),
  end=c(17774665,81284775,81770047,94342836,93148385))
# GRCh38. Keep one record per position and unordered allele pair.
load_summary <- function(name){
 x <- fread(file.path(src,name))
 x[,key:=paste(chrom,pos,pmin(a0,a1),pmax(a0,a1),sep=":")]
 x[!duplicated(key)]
}
o <- load_summary("finngen_selected.csv")
cases <- 13268; controls <- 394725
tables <- list(); outputs <- list(); plots <- list()
for(i in seq_len(nrow(genes))){
 g <- genes$gene[i]; ch <- genes$chr[i]
 lo <- genes$start[i]-1000000; hi <- genes$end[i]+1000000
 p <- load_summary(paste0(g,"_extracted.csv"))
 d <- merge(p,o,by="key",suffixes=c(".protein",".ibs"))
 d <- d[chrom.protein==ch & between(pos.protein,lo,hi) &
       is.finite(beta.protein)&is.finite(beta.ibs)&is.finite(se.protein)&
       is.finite(se.ibs)&se.protein>0&se.ibs>0]
 stopifnot(nrow(d)>0,uniqueN(d$N)==1,!anyDuplicated(d$key),all(grepl(paste0("_",g,"_"),d$source_file)))
 fwrite(d,file.path(dest,paste0(g,"_coloc_primary_shared.csv")))
 a <- with(d,list(beta=beta.protein,varbeta=se.protein^2,snp=key,position=pos.protein,type="quant",sdY=1,N=unique(N)))
 b <- with(d,list(beta=beta.ibs,varbeta=se.ibs^2,snp=key,position=pos.ibs,type="cc",s=cases/(cases+controls),N=cases+controls))
 fit <- function(prior) coloc.abf(a,b,p1=1e-4,p2=1e-4,p12=prior)
 main <- fit(1e-5)
 pp <- unname(main$summary[paste0("PP.H",0:4,".abf")])
 stopifnot(abs(sum(pp)-1)<1e-8,main$summary["nsnps"]==nrow(d))
 tab <- data.table(Protein=g,Chr=ch,Start_GRCh38_bp=lo,End_GRCh38_bp=hi,Protein_N=unique(d$N),Shared_variants_n=nrow(d))
 for(k in 0:4) tab[[paste0("PPH",k)]] <- pp[k+1]
 tab[["PPH4_p12_1e-6"]] <- unname(fit(1e-6)$summary["PP.H4.abf"])
 tab[["PPH4_p12_5e-6"]] <- unname(fit(5e-6)$summary["PP.H4.abf"])
 tables[[g]] <- tab
 outputs[[g]] <- data.table(Protein=g,main$results)
 if(g %in% c("HGF","HPGDS")) plots[[g]] <- d
}
write.csv(rbindlist(tables),file.path(dest,"Table_S4.csv"),row.names=FALSE)
write.csv(rbindlist(outputs),file.path(dest,"Regional_outputs.csv"),row.names=FALSE)
pdf(file.path(dest,"Regional_associations.pdf"),width=9,height=6.5)
for(g in names(plots)){
 d <- plots[[g]]
 par(mfrow=c(2,1),mar=c(3.6,4.8,2.6,1))
 for(j in c("protein","ibs")){
  z <- d[[paste0("beta.",j)]]/d[[paste0("se.",j)]]
  y <- (-log(2)-pnorm(-abs(z),log.p=TRUE))/log(10)
  plot(d$pos.protein/1e6,y,pch=16,cex=.45,col=if(j=="protein")"#15736A99" else "#42589499",
    xlab=paste0("GRCh38  |  chr",d$chrom.protein[1]," (Mb)"),ylab="-log10(P), Wald test",
    main=paste(g,if(j=="protein")"plasma pQTL" else "IBS, FinnGen R12",paste0("  (",nrow(d)," shared variants)")),bty="l")
 }
}
dev.off()
capture.output(sessionInfo(),file=file.path(dest,"sessionInfo.txt"))
print(rbindlist(tables)[,.(Protein,Shared_variants_n,PPH4)])

