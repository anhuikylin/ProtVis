# Read only primary measurements. Never import published P values or fitted effects.
.pf_num <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  if (any(!is.na(x) & nzchar(trimws(x)) & !is.finite(y))) stop("Expected numeric measurements or blank cells.")
  y
}

.pf_matrix <- function(d, cols) {
  if (!all(cols %in% names(d))) stop("Missing sample columns: ", paste(setdiff(cols, names(d)), collapse=", "))
  m <- do.call(cbind, lapply(d[cols], .pf_num))
  if (any(m < 0, na.rm=TRUE)) stop("Use non-negative linear abundances.")
  m
}

.pf_z <- function(v) {
  v[!is.finite(v)] <- NA_real_
  s <- stats::sd(v, na.rm=TRUE)
  if (!is.finite(s) || s == 0) return(v * 0)
  (v - mean(v, na.rm=TRUE))/s
}

.pf_test <- function(a,b,equal=FALSE) {
  a <- a[is.finite(a)]
  b <- b[is.finite(b)]
  if (min(length(a),length(b)) < 2L) return(NA_real_)
  tryCatch(stats::t.test(a,b,var.equal=equal,paired=FALSE,alternative="two.sided")$p.value,
           error=function(e) NA_real_)
}

.pf_stars <- function(p) {
  ifelse(is.na(p),"NA",ifelse(p<.001,"***",ifelse(p<.01,"**",ifelse(p<.05,"*","ns"))))
}

.pf_family <- function(d, panel) {
  .pf_require(d,c("GeneID","Enzyme Family"))
  if (panel=="S5" && "Plotted in S5" %in% names(d))
    d <- d[tolower(trimws(d[["Plotted in S5"]])) %in% "yes",,drop=FALSE]
  if (!nrow(d) || anyDuplicated(d$GeneID)) stop("Expected unique protein IDs for ",panel)
  fam <- trimws(d[["Enzyme Family"]])
  out <- data.frame(enzyme=unique(fam))
  detail <- data.frame(ID=d$GeneID,enzyme=fam)
  for (stage in c("VE-V2","V4-V8")) {
    cols <- paste0("Raw ",rep(c("B73","Y12"),each=3),"_Shoot_",stage,"_",1:3)
    m <- .pf_matrix(d,cols)
    m[m==0] <- NA_real_
    z <- t(apply(log2(m),1,.pf_z))
    for (i in 1:2) {
      key <- paste(c("B73","Y12")[i],stage,sep="_")
      u <- rowMeans(z[,(3*i-2):(3*i),drop=FALSE],na.rm=TRUE)
      detail[[key]] <- u
      out[[key]] <- vapply(out$enzyme,function(k) mean(u[fam==k],na.rm=TRUE),0.0)
    }
  }
  list(family=out,protein=detail)
}

.pf_require <- function(d, cols) {
  if (!nrow(d) || !all(cols %in% names(d)) ||
      any(vapply(d[cols],function(z) any(is.na(z) | !nzchar(trimws(z))),TRUE)))
    stop("Missing required fields or values: ",paste(cols,collapse=", "))
}

.pf_met <- function(d) {
  .pf_require(d,c("variable_id","name","family"))
  if (anyDuplicated(d$variable_id)) stop("Duplicate metabolite ID.")
  stages <- c("VE","V1","V2","V4")
  keys <- unlist(lapply(c("Shoot","Root"),function(t) paste(t,stages,sep="_")))
  cols <- unlist(lapply(keys,function(k) paste(rep(c("B73","Y12"),each=3),k,1:3,sep="_")))
  raw <- .pf_matrix(d,cols)
  zz <- raw
  zz[zz==0] <- NA_real_
  zz <- t(apply(log2(zz),1,.pf_z))
  colnames(zz) <- cols
  pv <- vapply(seq_along(keys),function(i) {
    j <- (i-1)*6
    vapply(seq_len(nrow(d)),function(r) .pf_test(raw[r,j+1:3],raw[r,j+4:6]),0.0)
  },numeric(nrow(d)))
  dim(pv) <- c(nrow(d),length(keys))
  colnames(pv) <- keys
  # Missing cells are neutral only for the distance calculation.
  idx <- unlist(lapply(unique(d$family),function(k) {
    rows <- which(d$family==k)
    if (length(rows)<2) return(rows)
    z <- zz[rows,,drop=FALSE]
    z[!is.finite(z)] <- 0
    rows[stats::hclust(stats::dist(z),method="ward.D2")$order]
  }))
  info <- d[idx,c("variable_id","name","family"),drop=FALSE]
  list(info=info,z=zz[idx,,drop=FALSE],p=pv[idx,,drop=FALSE],raw=raw[idx,,drop=FALSE])
}

.pf_compare <- function(d) {
  .pf_require(d,c("panel","trait","unit","stage","group","replicate"))
  if (!"value" %in% names(d)) stop("Missing value column.")
  d$value <- .pf_num(d$value)
  if (anyDuplicated(d[c("panel","stage","group","replicate")])) stop("Duplicate replicate within a panel, stage and group.")
  do.call(rbind,lapply(unique(d$panel),function(k) {
    g <- d[d$panel==k,,drop=FALSE]
    if (length(unique(g$trait))!=1 || length(unique(g$unit))!=1) stop("Use one trait and unit per panel.")
    groups <- unique(g$group)
    if (length(groups)!=2) stop("Expected two groups per panel.")
    do.call(rbind,lapply(unique(g$stage),function(s) {
      block <- g[g$stage==s,,drop=FALSE]
      vals <- lapply(groups,function(n) stats::na.omit(block$value[block$group==n]))
      if (any(lengths(vals)<2)) stop("Need two measurements per group: ",k," / ",s)
      data.frame(panel=k,trait=g$trait[1],unit=g$unit[1],stage=s,group=groups,
        n=lengths(vals),mean=vapply(vals,mean,0.0),sd=vapply(vals,stats::sd,0.0),
        P=.pf_test(vals[[1]],vals[[2]],TRUE))
    }))
  }))
}

.pf_sheets <- function(path) {
  tabs <- readxl::excel_sheets(path)
  read <- function(key,skip=1L) {
    d <- as.data.frame(readxl::read_excel(path,sheet=key,skip=skip,col_types="text",
                          .name_repair="minimal"),check.names=FALSE)
    d[!is.na(d[[1]]) & !startsWith(d[[1]],"Note."),,drop=FALSE]
  }
  out <- list()
  if ("TableS14"%in%tabs) out$S4 <- .pf_family(read("TableS14"),"S4")
  if ("TableS16"%in%tabs) out$S5 <- .pf_family(read("TableS16"),"S5")
  if ("TableS17"%in%tabs) out$S6 <- .pf_met(read("TableS17"))
  if ("Reactions"%in%tabs) out$reactions <- read("Reactions",0L)
  rows <- list()
  if ("TableS15"%in%tabs) {
    d <- read("TableS15",2L)
    if (!identical(names(d)[1:9],c("Tissue","Stage","Monomer",rep(paste("Rep",1:3),2))))
      stop("Unexpected TableS15 layout.")
    hdr <- readxl::read_excel(path,sheet="TableS15",range="D2:I2",col_names=FALSE,.name_repair="minimal")
    if (!startsWith(as.character(hdr[[1]]),"B73") || !startsWith(as.character(hdr[[4]]),"Y12"))
      stop("TableS15 must list B73 before Y12.")
    d <- d[d$Monomer %in% c("G","S"),,drop=FALSE]
    for (j in 1:6) rows[[j]] <- data.frame(
      panel=paste0(ifelse(d$Tissue=="Shoot","6","S7"),ifelse(d$Monomer=="G","A","B")),
      trait=paste(d$Tissue,d$Monomer,"lignin"),unit="umol/g",stage=d$Stage,
      group=if(j<=3)"B73" else "Y12",replicate=(j-1)%%3+1,value=d[[3+j]])
  }
  for (k in intersect(c("TableS18","TableS19"),tabs)) {
    d <- read(k)
    if(!identical(sub(" .*","",names(d)[2:3]),c("B73","Y12"))) stop("Check genotype order in ",k)
    vessel <- k=="TableS18"
    for (j in 2:3) rows[[length(rows)+1]] <- data.frame(
      panel=if(vessel)"6D" else "6E",trait=if(vessel)"Vessel diameter" else "Water conductivity",
      unit=if(vessel)"um" else "uL/min/cm/kPa",stage="Leaf",group=c("B73","Y12")[j-1],
      replicate=d[[1]],value=d[[j]])
  }
  if ("TableS20"%in%tabs) {
    d <- read("TableS20")
    rows[[length(rows)+1]] <- data.frame(panel="6H",trait="Anthocyanin",unit="index/g DW",
      stage=d$Condition,group=d$Genotype,replicate=d$Replicate,value=d[[4]])
  }
  if ("Phenotypes"%in%tabs)
    rows[[length(rows)+1]] <- read("Phenotypes",0L)[c("panel","trait","unit","stage","group","replicate","value")]
  if (length(rows)) {
    out$raw <- do.call(rbind,rows)
    out$raw$value <- .pf_num(out$raw$value)
    out$stats <- .pf_compare(out$raw)
  }
  if (!length(setdiff(names(out),"reactions"))) stop("Supply study sheets TableS14-S20 or Phenotypes.")
  out
}
