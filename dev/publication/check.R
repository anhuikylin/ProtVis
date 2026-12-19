# Compare a result archive against the study workbook independently of the pipeline.
local({
  target <- Sys.getenv("PROTVIS_OUTPUT","publication_results.zip")
  reference <- Sys.getenv("PROTVIS_REFERENCE","../reference/Supplemental_Tables_final.xlsx")
  ref <- function(i) {
    a <- as.data.frame(readxl::read_excel(reference,sheet=paste0("TableS",i),skip=1,
                                           col_types="text",.name_repair="minimal"))
    a[!is.na(a[[1]]) & !startsWith(a[[1]],"Note."),,drop=FALSE]
  }
  tab <- function(name) {
    con <- unz(target,paste0(name,".csv"),open="r")
    on.exit(close(con))
    read.csv(con,check.names=FALSE)
  }
  compare <- function(x,y,tol=1e-6) {
    x <- as.numeric(as.matrix(x))
    y <- as.numeric(as.matrix(y))
    stopifnot(length(x)==length(y),identical(is.na(x),is.na(y)),
              all(abs(x-y)<=tol,na.rm=TRUE))
  }
  align <- function(a,ids) {
    stopifnot(!anyDuplicated(a$ID),!anyDuplicated(ids),setequal(a$ID,ids))
    a[match(ids,a$ID),,drop=FALSE]
  }
  label <- function(x) gsub(" ","_",x,fixed=TRUE)
  samples <- tab("samples")
  stopifnot(nrow(samples)==30L,setequal(samples$sample_id,ref(3)[[1]]))
  cat("PASS S3 sample IDs\n")
  for (i in 4:7) {
    a <- ref(i)
    v <- align(tab(paste0("S",i)),a[[1]])
    cols <- names(a)[-1]
    stopifnot(setequal(names(v)[-1],cols))
    compare(v[cols],a[-1],if (i==7) 5.001e-5 else 1e-7)
    cat("PASS S",i,"\n",sep="")
  }
  a <- ref(8)
  counts <- tab("S9")
  b <- ref(9)
  stopifnot(nrow(counts)==5L,nrow(b)==5L)
  for (i in 1:5) {
    key <- label(b[i,1])
    e <- a[,(i-1)*8+2:9]
    use <- !is.na(e[[1]])
    d <- align(tab(paste0("S8_",key)),a[[1]][use])
    e <- e[use,]
    compare(d[c("logFC","AveExpr","t","B_fixed_prior")],e[c(1,2,3,6)])
    compare(d[c("P.Value","adj.P.Val")],e[c(4,5)],1e-10)
    reg <- sub("^Downregulated$","Y12-enriched",sub("^Upregulated$","B73-enriched",d$regulation))
    stopifnot(all(reg==e[[7]]),all(d$B73_retained==!startsWith(e[[8]],"Y12-only")),
              all(d$Y12_retained==!startsWith(e[[8]],"B73-only")))
    compare(counts[counts$stage==key,-1],c(nrow(d),unlist(b[i,2:4])),0)
    cat("PASS S8/S9",key,nrow(d),"\n")
  }
  ora <- tab("significant")
  found <- integer()
  for (i in 10:11) {
    a <- ref(i)
    for (j in seq_len(nrow(a))) {
      ix <- which(ora$stage==label(a[j,1]) & ora$direction==c("B73","Y12")[i-9] & ora$term==a[j,2])
      stopifnot(length(ix)==1)
      found <- c(found,ix)
      r <- ora[ix,]
      compare(r[c("p","adjusted","hits")],a[j,c(6,7,9)],1e-10)
      stopifnot(setequal(strsplit(r$proteins,"/")[[1]],strsplit(a[j,10],"/")[[1]]),
                a[j,4]==paste0(r$hits,"/",r$mapped),a[j,5]==paste0(r$size,"/",r$total))
    }
  }
  stopifnot(identical(sort(found),seq_len(nrow(ora))))
  cat("PASS S10/S11",nrow(ora),"\n")
  g <- tab("GSEA_summary")
  h <- tab("GSEA_hits")
  a <- ref(12)
  b <- ref(13)
  stopifnot(nrow(g)==6,nrow(a)==6,nrow(h)==nrow(b))
  for (i in 1:6) {
    key <- label(a[i,3])
    term <- a[i,1]
    d <- g[g$stage==key & g$term==term,]
    stopifnot(nrow(d)==1,d$permutations==50000)
    compare(d[c("ranked","hits","leading_edge","ES")],a[i,c(4,6,7,8)])
    compare(d$NES,a[i,9],5.001e-5)
    compare(d$P,a[i,10],1e-12)
    stopifnot(d$same_n > 0, d$same_n <= d$permutations, d$tail_count <= d$same_n)
    compare(d$P_same,(1+d$tail_count)/(1+d$same_n),1e-12)
    compare(d$P,d$P_same,1e-12)
    compare(d$P_legacy,(1+d$tail_count)/(1+d$permutations),1e-12)
    e <- b[b[[1]]==term & label(b$Comparison)==key,]
    y <- align(h[h$stage==key & h$term==term,],e[["Protein ID"]])
    compare(y$rank,e$Rank,0)
    compare(y$logFC,e$log2FC)
    compare(y$adjusted,e$adj.P.Val,1e-10)
    stopifnot(all(y$leading_edge==(e[["Leading-Edge"]]=="Yes")))
    cat("PASS S12/S13",key,term,d$NES,d$P,nrow(y),"ranks\n")
  }
  for (part in c("Root","Shoot")) {
    v <- tab(paste0("PCA_",part))
    vars <- vapply(v[grep("^PC[0-9]+$",names(v))],var,0.0)
    compare(100*vars[1:2]/sum(vars),if (part=="Root") c(43.1,12.6) else c(47.2,18.9),0.051)
    cat("PASS PCA",part,"\n")
  }
})
