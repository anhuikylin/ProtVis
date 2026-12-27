.pf_cols <- c("#407DA6","#309679")
.pf_heat <- function(z) {
  ramp <- grDevices::colorRampPalette(c("#2868AE","#FFFFFF","#B72537"))(201)
  ifelse(is.finite(z),ramp[round(pmin(2,pmax(-2,z))*50)+101],"#C8CCD1")
}

.pf_canvas <- function(x,y) {
  graphics::par(mar=rep(0,4),xaxs="i",yaxs="i")
  graphics::plot.new()
  graphics::plot.window(x,y)
}

.pf_text <- function(x,y,label,width,cex=1,...) {
  graphics::text(x,y,label,cex=min(cex,width/max(.001,graphics::strwidth(label))),...)
}

.pf_path <- function(f,panel,custom=NULL) {
  if (!is.null(custom)) {
    .pf_require(custom,c("panel","substrate","enzyme","product"))
    rows <- custom[custom$panel==panel,,drop=FALSE]
    if (nrow(rows)) return(rows)
  }
  # Representative reaction routes, not estimates of biochemical flux.
  edges <- if(panel=="S4") c(
    "Phenylalanine|PAL|Cinnamic acid","Cinnamic acid|C4H|p-Coumaric acid",
    "p-Coumaric acid|4CL|p-Coumaroyl-CoA","p-Coumaroyl-CoA|HCT|p-Coumaroyl shikimate",
    "p-Coumaroyl shikimate|C3'H|Caffeoyl shikimate","Caffeoyl shikimate|HCT|Caffeoyl-CoA",
    "Caffeoyl-CoA|CCoAOMT|Feruloyl-CoA","p-Coumaroyl-CoA|CCR|p-Coumaraldehyde",
    "p-Coumaraldehyde|CAD|p-Coumaryl alcohol (H)","Feruloyl-CoA|CCR|Coniferaldehyde",
    "Coniferaldehyde|CAD|Coniferyl alcohol (G)","Coniferaldehyde|F5H|5-Hydroxyconiferaldehyde",
    "5-Hydroxyconiferaldehyde|COMT|Sinapaldehyde","Sinapaldehyde|CAD|Sinapyl alcohol (S)"
  ) else c("p-Coumaroyl-CoA + malonyl-CoA|CHS|Naringenin chalcone",
    "Naringenin chalcone|CHI|Naringenin","Naringenin|FNS|Apigenin",
    "Apigenin|F3'H family|Luteolin","Luteolin|COMT|Chrysoeriol",
    "Naringenin|F3H|Dihydrokaempferol","Dihydrokaempferol|F3'H family|Dihydroquercetin",
    "Dihydroquercetin|FLS|Quercetin","Dihydroquercetin|DFR|Leucocyanidin",
    "Leucocyanidin|ANS|Cyanidin","Cyanidin|ANR|Epicatechin")
  a <- do.call(rbind,strsplit(edges,"|",fixed=TRUE))
  data.frame(panel,substrate=a[,1],enzyme=a[,2],product=a[,3])
}

.pf_draw_path <- function(f,edges,panel) {
  n <- nrow(edges)
  .pf_canvas(c(0,100),c(-1.8,n+2.6))
  graphics::text(1,n+1.9,paste(panel,if(panel=="S4")"Phenylpropanoid and lignin" else "Flavonoid biosynthesis"),adj=0,font=2,cex=1.28)
  graphics::text(c(17,50,83),n+1,c("Substrate","Enzyme","Product"),font=2)
  for (i in seq_len(n)) {
    y <- n-i+.35
    e <- edges[i,]
    .pf_text(17,y,e$substrate,31)
    .pf_text(83,y,e$product,31)
    graphics::arrows(34,y,66,y,length=.07,lwd=.65,col="#526373")
    .pf_text(50,y+.26,e$enzyme,24,.88)
    v <- unlist(f[match(e$enzyme,f$enzyme),2:5])
    x <- c(43,46.5,50.5,54)
    graphics::rect(x,y-.36,x+3,y-.07,col=.pf_heat(v),border="#ADB7BD",lwd=.35)
  }
  graphics::text(1,-.54,"Cells: B73 / Y12 at VE-V2, then B73 / Y12 at V4-V8",adj=0,cex=.84)
  graphics::text(1,-1.27,"Stage z-score",adj=0,cex=.82)
  graphics::rect(22:61,-1.45,23:62,-1.09,col=.pf_heat(seq(-2,2,length.out=40)),border=NA)
  graphics::text(c(19,42,65),-1.28,c("-2","0","+2"),cex=.76)
  graphics::rect(70,-1.47,73,-1.07,col="#C8CCD1",border=NA)
  graphics::text(74,-1.28,"No plotted value",adj=0,cex=.8)
}

.pf_draw_met <- function(m) {
  n <- nrow(m$z)
  .pf_canvas(c(0,100),c(-2.6,n+4))
  graphics::text(1,n+3.2,"S6    Metabolite profiles",font=2,adj=0,cex=1.3)
  graphics::text(c(52,84),n+3.2,c("Shoot","Root"),font=2,cex=1.2)
  for (j in 1:8) {
    x <- 36+(j-1)*8
    graphics::text(x+4,n+2.2,c("VE","V1","V2","V4")[(j-1)%%4+1],font=2)
    graphics::text(c(x+1.55,x+4.65),n+1.3,c("B73","Y12"),cex=.65)
    for (l in 1:6) {
      y <- n-seq_len(n)+1
      graphics::rect(x+l-1,y-.48,x+l,y+.48,col=.pf_heat(m$z[,(j-1)*6+l]),border=NA)
    }
    stars <- .pf_stars(m$p[,j])
    graphics::text(x+7,n-seq_len(n)+1,ifelse(stars=="ns","",stars),cex=.65)
  }
  starts <- which(!duplicated(m$info$family))
  ends <- c(starts[-1]-1,n)
  for (i in seq_len(n)) .pf_text(7,n-i+1,m$info$name[i],28,.83,adj=.0)
  for (i in seq_along(starts)) {
    y <- n-starts[i]+1.5
    graphics::segments(1,y,100,y,col="#6C7D8C",lwd=.55)
    graphics::text(3.5,n-(starts[i]+ends[i])/2+1,letters[i],font=2)
  }
  graphics::text(1,-.23,"Row z-score",adj=0,cex=.8)
  graphics::rect(17:35,-.42,18:36,-.04,col=.pf_heat(seq(-2,2,length.out=19)),border=NA)
  graphics::text(c(15,38),-.23,c("-2","+2"),cex=.74)
  graphics::text(41,-.23,"Welch P: * <0.05   ** <0.01   *** <0.001   |   grey: missing",adj=0,cex=.75)
  labels <- paste0(letters[seq_along(starts)],"  ",m$info$family[starts])
  for (i in seq_along(labels)) .pf_text(1+((i-1)%%3)*33,-1-floor((i-1)/3)*.75,labels[i],31,.73,adj=0)
}

.pf_draw_trait <- function(raw,s) {
  stages <- unique(s$stage)
  xpos <- rep(seq_along(stages),each=2)+c(-.18,.18)
  lim <- range(0,raw$value,s$mean-s$sd,s$mean+s$sd,na.rm=TRUE)
  span <- max(diff(lim),1e-12)
  graphics::par(mar=c(3,4.8,3,1),mgp=c(2.9,.7,0),las=1)
  graphics::plot(NA,xlim=c(.5,length(stages)+.5),ylim=lim+c(-.04,.34)*span,xaxt="n",
       bty="l",xlab="",ylab=s$unit[1],main=paste(s$panel[1],s$trait[1]),cex.main=1)
  graphics::axis(1,seq_along(stages),stages,tick=FALSE)
  graphics::rect(xpos-.145,0,xpos+.145,s$mean,col=grDevices::adjustcolor(.pf_cols,.63),border=NA)
  graphics::segments(xpos,s$mean-s$sd,xpos,s$mean+s$sd)
  for (v in c(-1,1)) graphics::segments(xpos-.05,s$mean+v*s$sd,xpos+.05,s$mean+v*s$sd)
  for (i in seq_along(xpos)) {
    vals <- raw$value[raw$stage==s$stage[i] & raw$group==s$group[i]]
    graphics::points(xpos[i]+.103*sin(seq_along(vals)*2.4),vals,pch=1,cex=if(length(vals)>25).45 else .72)
  }
  for (i in seq_along(stages)) {
    graphics::segments(i-.18,lim[2]+.055*span,i+.18,lim[2]+.055*span)
    pv <- s$P[2*i]
    graphics::text(i,lim[2]+.13*span,if(is.na(pv))"P unavailable" else if(pv<.0001) "P < 0.0001" else paste("P =",format.pval(pv,digits=2)),cex=.83)
  }
  graphics::legend("top",unique(s$group),fill=.pf_cols,horiz=TRUE,bty="n",cex=.82)
}

.pf_terms <- c(map00940="Phenylpropanoid biosynthesis",M00039="Monolignol biosynthesis",M00137="Flavanone biosynthesis")

.pf_draw_table <- function(s) {
  .pf_canvas(c(0,100),c(0,10))
  graphics::text(1,9.4,"5D    Shoot proteome enrichment",adj=0,font=2,cex=1.18)
  cols <- c(1,36,49,60,70,80,93)
  showrow <- function(y,v,bold=FALSE) {
    for (i in seq_along(cols)) graphics::text(cols[i],y,v[i],adj=if(i==1)0 else .5,
      font=if(bold)2 else 1,cex=.9)
  }
  showrow(8.35,c("Pathway","Stage","Bg / Hits","ES","NES","P","Side"),TRUE)
  for (i in seq_len(nrow(s))) {
    z <- s[i,]
    showrow(8.35-i,c(.pf_terms[z$term],sub("Shoot_","",z$stage),
      paste(z$background,z$hits,sep="/"),sprintf("%+.3f",z$ES),sprintf("%+.2f",z$NES),
      if(is.na(z$P))"NA" else sprintf("%.4f",z$P),if(z$ES>0)"B73" else "Y12"))
  }
  graphics::abline(h=c(8.94,7.87,1.8),lwd=.75)
  graphics::text(1,1.15,"Side denotes score direction. Background sizes are study annotations.",adj=0,cex=.78)
  graphics::text(1,.46,"Historical P uses all draws and the observed tail. Exploratory only. NA = permutations off.",adj=0,cex=.78)
}

.pf_tracks <- function(x,st) {
  ids <- x$S8[[st]]$ID
  m <- x$S6[rownames(x$S6)%in%ids,x$samples$stage==st,drop=FALSE]+1
  fc <- (m[,1]+m[,2]+m[,3])/3-(m[,4]+m[,5]+m[,6])/3
  o <- .pv_pub_order(fc)
  z <- data.frame(rank=seq_along(o),ID=rownames(m)[o],metric=unname(fc[o]),x$GSEA[[st]]$curves)
  hits <- x$GSEA[[st]]$hits
  if (!all(z$ID[hits$rank]==hits$ID)) stop("GSEA rank mismatch.")
  for (term in names(.pf_terms)) z[[paste0(term,"_hit")]] <- z$rank %in% hits$rank[hits$term==term]
  z
}

.pf_draw_gsea <- function(tracks,s,term,panel) {
  graphics::par(mfrow=c(1,2),oma=c(1.6,0,2,0))
  for (st in names(tracks)) {
    d <- tracks[[st]]
    a <- s[s$stage==st & s$term==term,]
    n <- nrow(d)
    hit <- d$rank[d[[paste0(term,"_hit")]]]
    graphics::par(mar=c(3.5,3.6,2,.8),mgp=c(2,.55,0),cex=1)
    graphics::plot(NA,xlim=c(1,n),ylim=c(-.68,1.16),xaxs="i",yaxt="n",ylab="",bty="n",
         xlab="Protein rank",main=gsub("_"," ",st),cex.main=1,cex.axis=.85)
    graphics::axis(2,at=c(-.5,0,.5),las=1,cex.axis=.8)
    graphics::mtext("Running ES",2,line=2.1,at=0,cex=.84)
    graphics::abline(h=0,col="grey70",lty=2)
    graphics::lines(d$rank,d[[term]],col="#197D65",lwd=1.5)
    graphics::segments(hit,.64,hit,.76,lwd=.5)
    ends <- round(seq(1,n+1,length.out=401))
    avg <- vapply(1:400,function(i) mean(d$metric[ends[i]:(ends[i+1]-1)]),0.0)
    graphics::rect(ends[-401],.92,ends[-1],.92+.13*avg/max(abs(d$metric)),
         border=NA,col=ifelse(avg>=0,.pf_cols[1],.pf_cols[2]))
    graphics::text(c(1,n),1.11,c("B73","Y12"),adj=.5,cex=.8,xpd=NA)
    graphics::text(n/2,1.11,"log2FC",cex=.82)
    graphics::text(n/2,-.62,sprintf("ES %.3f    NES %.2f    P %.4f",a$ES,a$NES,a$P),cex=.85)
  }
  graphics::mtext(paste(panel,.pf_terms[term]),3,outer=TRUE,font=2,cex=1)
  graphics::mtext("Historical all-draw P, observed tail (exploratory)",1,outer=TRUE,cex=.72)
}

.pf_embed <- function(x) {
  had <- exists(".Random.seed",.GlobalEnv,inherits=FALSE)
  if (had) old <- get(".Random.seed",.GlobalEnv)
  on.exit(if (had) assign(".Random.seed",old,.GlobalEnv) else
    if (exists(".Random.seed",.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv))
  m <- log2(x$S4[,sort(colnames(x$S4)),drop=FALSE])
  ok <- rowSums(!is.finite(m))==0 & rowSums(m)>0
  m <- m[!is.na(ok) & ok,,drop=FALSE]
  set.seed(10086L)
  if (!nrow(m)) stop("No complete rows for UMAP. Disable 4I to export other panels.")
  coords <- umap::umap(t(m),config=umap::umap.defaults)$layout
  data.frame(sample_id=colnames(m),UMAP1=coords[,1],UMAP2=coords[,2])
}

.pf_scatter <- function(d,meta,axes,lab) {
  info <- meta[match(d$sample_id,meta$sample_id),]
  lev <- unique(info$stage)
  pal <- c("#C1584A","#308973","#486CAC","#C88929","#885994")[seq_along(lev)]
  graphics::par(mar=c(4,4,2,1),oma=c(0,0,2,0),mgp=c(2.2,.65,0))
  graphics::plot(d[[2]],d[[3]],xlab=axes[1],ylab=axes[2],bty="l",pch=ifelse(info$genotype=="B73",21,24),
       bg=pal[match(info$stage,lev)],col="#314052",cex=1.2,main=lab)
  graphics::legend("top",inset=c(0,-.19),xpd=NA,horiz=TRUE,bty="n",cex=.76,
         legend=c("B73","Y12",sub("_"," ",lev)),pch=c(21,24,rep(15,length(lev))),col=c("black","black",pal))
}

.pf_ora <- function(d,lab) {
  if (!nrow(d)) {
    .pf_canvas(0:1,0:1)
    graphics::text(.5,.5,"No terms with adjusted P < 0.05")
    return(invisible(NULL))
  }
  keys <- unique(paste(d$direction,d$stage))
  keys <- keys[order(sub(" .*","",keys))]
  terms <- unique(d$pathway)
  n <- length(terms)
  .pf_canvas(c(0,100),c(-1.9,n+3))
  graphics::text(1,n+2.3,lab,font=2,adj=0,cex=1.25)
  xy <- seq(52,95,length.out=length(keys))
  for (j in seq_along(keys)) {
    v <- strsplit(keys[j]," ")[[1]]
    graphics::text(xy[j],n+1.2,paste(v[1],sub(".*_","",v[2]),sep="\n"),cex=.78)
  }
  for(i in seq_len(n)) {
    .pf_text(1,n+1-i,terms[i],44,.88,adj=0)
    graphics::segments(47,n+1-i,99,n+1-i,col="#E1E6EA")
  }
  pal <- grDevices::colorRampPalette(c("#124A86","#C1E5FA"))(101)
  graphics::points(xy[match(paste(d$direction,d$stage),keys)],n+1-match(d$pathway,terms),
    col=pal[1+round(100*d$adjusted/.05)],pch=16,cex=2.5*sqrt(d$hits/max(d$hits)))
  graphics::text(1,-.47,"Adjusted P",adj=0)
  graphics::rect(20:39,-.65,21:40,-.29,col=pal[round(seq(1,101,length.out=20))],border=NA)
  graphics::text(c(17,44),-.47,c("0","0.05"))
  graphics::text(52,-.47,"Hits",adj=0)
  counts <- unique(round(seq(min(d$hits),max(d$hits),length.out=3)))
  xx <- 63+12*(seq_along(counts)-1)
  graphics::points(xx,rep(-.47,length(xx)),pch=16,col=pal[35],cex=2.5*sqrt(counts/max(d$hits)))
  graphics::text(xx+4,-.47,counts)
}

# Match by group rather than by the incoming order of the sample columns.
.pf_count_data <- function(counts) {
  design <- unique(.pv_pub_design()[c("group", "genotype", "stage")])
  if (nrow(counts) != nrow(design) || !setequal(design$group, counts$group))
    stop("Expected the ten reporter groups for Figure 4C.")
  data.frame(Accession = design$genotype, Tissue = sub("_.*", "", design$stage),
    Stage = gsub("-", "\u2013", sub("^.*_", "", design$stage)),
    Identified_Proteins = counts$proteins[match(design$group, counts$group)],
    Fill_Color = c("#F1BCB0","#F6CCBC","#F7D9BC","#EFC1AE","#F8E3C8",
                   "#BED1E6","#C5E3EE","#C2E3D9","#D2EAE5","#DDD8EC"),
    Edge_Color = c("#C98576","#CE9683","#CCA582","#C48B76","#CCB18E",
                   "#7D9AB8","#7FAEC2","#7BAFA0","#86B5AC","#9B93B8"))
}

.pf_count_panel <- function(tab) {
  old <- graphics::par(mar=rep(0,4), xaxs="i", yaxs="i", lend="butt", ljoin="mitre")
  on.exit(graphics::par(old))
  graphics::plot.new()
  graphics::plot.window(c(0,93.5),c(0,43),asp=1)
  scale <- min(graphics::par("pin")*25.4/c(93.5,43))
  text <- function(x,y,s,bold=FALSE,align=0,pt=7)
    graphics::text(x,y,s,adj=c(align,.5),font=if (bold) 2 else 1,
                   cex=pt*scale/graphics::par("ps"),col="black")
  y <- function(i) 36.5-(i-.5)*2.75
  text(1.5,41,"C",TRUE,pt=10)
  text(c(7.5,21,29.5),39.8,c("Accession","Tissue","Stage"),TRUE)
  text(7.5,y(c(3,8)),c("B73","Y12"),TRUE)
  text(21,y(c(2,4.5,7,9.5)),rep(c("Root","Shoot"),2))
  text(29.5,y(1:10),tab$Stage)
  div <- y(c(3.5,5.5,8.5))
  graphics::segments(c(21,7.5,21),div,38.9,div,lty=3,lwd=.6*scale,col="#848484")
  n <- tab$Identified_Proteins
  upper <- max(10000,ceiling(max(n)/2000)*2000)
  x <- function(v) 39.5+49*v/upper
  mid <- y(1:10)
  graphics::rect(x(0),mid-1.1,x(n),mid+1.1,col=tab$Fill_Color,
                 border=tab$Edge_Color,lwd=.7*scale)
  inside <- n > upper*.2
  if (any(inside)) text(x(n[inside])-.88,mid[inside],n[inside],align=1)
  if (any(!inside)) text(x(n[!inside])+.88,mid[!inside],n[!inside])
  ticks <- seq(0,upper,2000)
  graphics::segments(x(0),9,x(upper),9,lwd=.75*scale)
  graphics::segments(x(ticks),9,x(ticks),8.15,lwd=.75*scale)
  text(x(ticks),6.35,ticks,align=.5)
  text(x(upper/2),3,"Identified protein number",align=.5)
}

.pf_curve_pdf <- function(file,curves,reference=FALSE) {
  grDevices::pdf(file,width=66.5/25.4,height=43/25.4,pointsize=7,useDingbats=FALSE,
    title=if (reference) "Figure 4D - reference from PDF coordinates" else "Calculated abundance")
  on.exit(grDevices::dev.off())
  .pf_curve_panel(curves,reference)
}

.pf_curve_panel <- function(curves,reference=FALSE) {
  old <- graphics::par(mar=rep(0,4),xaxs="i",yaxs="i",lend="butt")
  on.exit(graphics::par(old))
  graphics::plot.new()
  graphics::plot.window(c(0,66.5),c(0,43),asp=1)
  scale <- min(graphics::par("pin")*25.4/c(66.5,43))
  txt <- function(x,y,s,adj=.5,rot=0,pt=7,font=1)
    graphics::text(x,y,s,adj=c(adj,.5),srt=rot,cex=scale*pt/graphics::par("ps"),font=font)
  if (reference) {
    txt(2.5,40,"D",pt=10,font=2)
    txt(36.7,40,"PDF reference",pt=6)
  } else txt(36.7,40,if (is.null(curves$curve)) "By accession" else "By sample",font=2)
  x <- function(v) 12.7+48*v/max(10000,max(curves$rank))
  y <- function(v) 10.2+25*v
  graphics::rect(11,9,62.5,36.5,lwd=.75*scale)
  graphics::segments(11,y(0:1),62.5,y(0:1),lty=3,lwd=.7*scale)
  ticks <- seq(0,10000,2000)
  graphics::segments(x(ticks),9,x(ticks),8.2,lwd=.75*scale)
  txt(x(ticks),6.35,ticks)
  yt <- seq(0,1,.2)
  graphics::segments(10.2,y(yt),11,y(yt),lwd=.75*scale)
  txt(9.7,y(yt),sprintf("%.1f",yt),1)
  txt(36.7,3,"Proteins ranked high to low")
  txt(2.5,22.75,"Cumulative abundance",rot=90)
  for (i in 1:2) {
    key <- c("B73","Y12")[i]
    z <- curves[curves$group==key,]
    col <- c("#D55740","#455C91")[i]
    paths <- if (is.null(z$curve)) list(z) else split(z,z$curve)
    ink <- if (length(paths)>1) grDevices::adjustcolor(col,alpha.f=.13) else col
    for (path in paths) graphics::lines(x(path$rank),y(path$cumulative),
      col=ink,lty=if (i==1) 1 else "43",lwd=.76*scale)
    graphics::segments(39,19-3*i,45,19-3*i,col=col,lty=i,lwd=scale)
    txt(46.5,19-3*i,key,0)
  }
}

.pf_abundance_pdf <- function(file, panel, curves=NULL) {
  w <- if (is.null(curves)) 93.5 else 160
  if (capabilities("cairo")) grDevices::cairo_pdf(file,width=w/25.4,height=43/25.4,
    family="Arial",pointsize=7)
  else grDevices::pdf(file,width=w/25.4,height=43/25.4,pointsize=7,useDingbats=FALSE)
  on.exit(grDevices::dev.off())
  if (!is.null(curves)) graphics::layout(matrix(1:2,1),widths=c(93.5,66.5))
  .pf_count_panel(panel)
  if (!is.null(curves)) .pf_curve_panel(curves)
}

.pf_qc <- function(x,counts,curve) {
  graphics::par(mfrow=c(3,2),mar=c(4.6,3.9,2.1,1.6),mgp=c(2.25,.55,0),cex=.91)
  cols <- .pf_cols[match(x$samples$genotype,c("B73","Y12"))]
  .pf_count_panel(.pf_count_data(counts))
  .pf_curve_panel(curve)
  for (key in c("S4","S5")) {
    m <- x[[key]]
    graphics::image(seq_len(ncol(m)),seq_len(nrow(m)),t(is.na(m)*1),zlim=c(0,1),useRaster=TRUE,
      col=c("#A2D5E8","#697885"),main=if(key=="S4")"4E   Before imputation" else "4F   After imputation",
      xlab="Sample index",ylab="Protein index",sub=paste(sum(is.na(m)),"missing cells (grey)"))
  }
  for (key in c("S5","S6")) {
    graphics::boxplot(x[[key]],outline=FALSE,col=cols,xaxt="n",border="#33475C",boxlwd=.6,
            main=if(key=="S5") "4G   Before normalization" else "4H   After normalization",
            xlab="Sample index",ylab="Intensity")
    graphics::axis(1,at=c(1,5,10,15,20,25,30))
  }
}

# Align the two axes by sample ID. Leave the source S7 assay untouched.
.pf_corr_order <- function(m) {
  design <- .pv_pub_design()
  ids <- design$sample_id[order(match(design$group, unique(design$group)), design$replicate)]
  if (!identical(dim(m), c(length(ids), length(ids))) ||
      !setequal(rownames(m), ids) || !setequal(colnames(m), ids))
    stop("Figure 4J requires one correlation per pair of reporter samples.")
  m[ids, ids, drop = FALSE]
}

.pf_corr_colors <- function(r, low_col = "#80B8CF", mid_col = "#FFFFFF", high_col = "#E19782", min_val = -0.5, max_val = 1.0) {
  if (!is.finite(min_val) || !is.finite(max_val) || min_val >= max_val) { min_val <- -0.5; max_val <- 1.0 }
  use_pub <- identical(toupper(low_col), "#80B8CF") && identical(toupper(mid_col), "#FFFFFF") && identical(toupper(high_col), "#E19782") && isTRUE(all.equal(min_val, -0.5)) && isTRUE(all.equal(max_val, 1.0))
                                 if (use_pub) {
  ramp <- grDevices::colorRamp(c("#80B8CF", "#B2DAE8", "#FFFFFF", "#FCE6D9", "#F6CBBA", "#E19782")); rgb <- ramp(stats::approx(c(-0.5, -0.25, 0, 0.375, 0.625, 1), seq(0, 1, length.out = 6), xout = as.vector(r), rule = 2)$y)
                             } else { mid_val <- if (min_val < 0 && max_val > 0) 0 else (min_val + max_val) / 2; ramp <- grDevices::colorRamp(c(low_col, mid_col, high_col)); rgb <- ramp(stats::approx(c(min_val, mid_val, max_val), c(0, 0.5, 1), xout = as.vector(r), rule = 2)$y) }
  grDevices::rgb(rgb, maxColorValue=255)
}

.pf_corr <- function(m, panel_label = "J", low_col = "#80B8CF", mid_col = "#FFFFFF", high_col = "#E19782", min_val = -0.5, max_val = 1.0, method_label = "Pearson r") {
  m <- .pf_corr_order(m)
  if (any(!is.finite(m))) stop("Figure 4J requires finite Pearson coefficients.")
  old <- graphics::par(mar=rep(0,4), xaxs="i", yaxs="i", lend="butt", ljoin="mitre")
  on.exit(graphics::par(old))
  graphics::plot.new()
  graphics::plot.window(c(0,772),c(680,0),asp=1)
  scale <- min(graphics::par("pin") / c(772,680))
  size <- scale * 72 / graphics::par("ps")
  label <- function(x,y,s,bold=FALSE,pt=30)
    graphics::text(x,y,s,cex=pt*size,font=if (bold) 2 else 1)
  line <- function(x,y,x2,y2,col="black",w=3)
    graphics::segments(x,y,x2,y2,col=col,lwd=w*scale*96)
  # Three replicates per stage, with wider gaps at tissue/accession boundaries.
  xs <- seq(95,737,length.out=31)
  ys <- seq(105,576,length.out=31)
  i <- row(m)
  j <- col(m)
  graphics::rect(xs[j],ys[i],xs[j+1],ys[i+1],col=.pf_corr_colors(m, low_col = low_col, mid_col = mid_col, high_col = high_col, min_val = min_val, max_val = max_val),border=NA)
  cuts <- seq(3,27,3)
  widths <- ifelse(cuts %in% c(9,15,24),8,3)
  line(xs[cuts+1],105,xs[cuts+1],576,"white",widths)
  line(95,ys[cuts+1],737,ys[cuts+1],"white",widths)
  graphics::rect(95,105,737,576,border="black",lwd=3*scale*96)
  accent <- c("#D98F7A","#7AB3CA")
  graphics::rect(77,c(109,344),89,c(338,573),col=c("#FCE7DE","#E0F3F9"),
                 border=accent,lwd=3*scale*96)
  label(42,c(221,456),c("B73","Y12"),TRUE)
  mid <- c(191,352,512,673)
  line(mid,576,mid,586)
  label(mid,605,rep(c("Root","Shoot"),2))
  line(c(104,428),628,c(405,728),628,accent,5)
  label(c(255,578),658,c("B73","Y12"))
  if (nzchar(panel_label)) label(38,48,panel_label,TRUE,40)
  label(159,79,method_label)
  key <- seq(268,717,length.out=257)
  graphics::rect(key[-257],69,key[-1]+.1,91,border=NA,
                 col=.pf_corr_colors(seq(min_val,max_val,length.out=256), low_col = low_col, mid_col = mid_col, high_col = high_col, min_val = min_val, max_val = max_val))
  graphics::rect(268,69,717,91,border="#475569",lwd=3*scale*96)
  at <- seq(268,717,length.out=4)
  line(at,61,at,69)
  label(at,40,sprintf("%.1f", seq(min_val, max_val, length.out = 4)))
}

.pf_corr_pdf <- function(path, m, panel_label = "J", low_col = "#80B8CF", mid_col = "#FFFFFF", high_col = "#E19782", min_val = -0.5, max_val = 1.0, method_label = "Pearson r", width = NULL, height = NULL) {
  w <- if (!is.null(width) && is.finite(width) && width > 0) width else 66/25.4; h <- if (!is.null(height) && is.finite(height) && height > 0) height else 66/25.4*680/772; grDevices::pdf(path,width=w,height=h,
                 pointsize=7,useDingbats=FALSE,title="Fig4J_Pearson")
  on.exit(grDevices::dev.off())
  .pf_corr(m, panel_label = panel_label, low_col = low_col, mid_col = mid_col, high_col = high_col, min_val = min_val, max_val = max_val, method_label = method_label)
}
.pf_is_pub_corr <- function(m) {
  if (!is.matrix(m) || any(!is.finite(m))) return(FALSE)
  ids <- .pv_pub_design()$sample_id
  identical(dim(m), c(length(ids), length(ids))) &&
    setequal(rownames(m), ids) && setequal(colnames(m), ids)
}

.pf_dist_panel <- function(vals, meta, stage = "normalization") {
  design <- .pv_pub_design()
  ids <- design$sample_id[design$sample_id %in% colnames(vals)]
  if (length(ids)) vals <- vals[, ids, drop = FALSE]
  gt <- meta$genotype[match(colnames(vals), meta$sample_id)]
  cols <- .pf_cols[match(gt, c("B73", "Y12"))]
  cols[is.na(cols)] <- "#a6d4cf"
  title <- switch(
    stage,
    imputation = "4G   Before normalization",
    normalization = "4H   After normalization",
    noise_correction = "Within-group intensities",
    transformation = "Transformed intensities",
    "Normalized distributions"
  )
  old <- graphics::par(mar = c(4.6, 3.9, 2.4, 1.6), mgp = c(2.25, .55, 0), cex = .91)
  on.exit(graphics::par(old))
  graphics::boxplot(
    as.data.frame(vals),
    outline = FALSE,
    col = cols,
    xaxt = "n",
    border = "#33475C",
    boxlwd = .6,
    main = title,
    xlab = "Sample index",
    ylab = "Intensity"
  )
  at <- if (ncol(vals) >= 30L) c(1, 5, 10, 15, 20, 25, 30) else seq_len(ncol(vals))
  graphics::axis(1, at = at)
}
.pf_ora_short_label <- function(term, pathway) {
  map <- c(
    map00040 = "Pentose &\nglucuronate",
    map00940 = "Phenylpropanoid\nbiosynthesis",
    map00052 = "Galactose\nmetabolism",
    map09109 = "Terpenoids &\npolyketides",
    map00902 = "Monoterpenoid\nbiosynthesis",
    map00480 = "Glutathione\nmetabolism",
    map09110 = "Other secondary\nmetabolites",
    map00061 = "Fatty acid\nbiosynthesis",
    map09191 = "Unclassified:\nmetabolism",
    map01004 = "Lipid biosynthesis\nproteins"
  )
  out <- unname(map[as.character(term)])
  miss <- is.na(out) | !nzchar(out)
  if (any(miss)) {
    raw <- as.character(pathway[miss])
    out[miss] <- vapply(raw, function(s) {
      paste(strwrap(s, width = 20), collapse = "\n")
    }, character(1L))
  }
  out
}
      
.pf_ora_pub <- function(d, group_view = "Shoot", show_all = FALSE) {
  if (!is.data.frame(d) || !nrow(d)) {
    .pf_canvas(0:1, 0:1)
    graphics::text(0.5, 0.5, "No enriched pathways with adjusted P < 0.05")
    return(invisible(NULL))
  }
  if ("adjusted" %in% names(d)) {
    d <- d[is.finite(d$adjusted) & d$adjusted < 0.05, , drop = FALSE]
  }
  if (!nrow(d)) {
    .pf_canvas(0:1, 0:1)
    graphics::text(0.5, 0.5, "No enriched pathways with adjusted P < 0.05")
    return(invisible(NULL))
  }
  all_stages <- unique(as.character(d$stage))
  if (identical(group_view, "Shoot")) {
    stages <- c("Shoot_VE-V2", "Shoot_V4-V8")
    stages <- stages[stages %in% all_stages]
    if (!length(stages)) stages <- all_stages[startsWith(all_stages, "Shoot")]
  } else if (identical(group_view, "Root")) {
    stages <- c("Root_VE", "Root_V1-V2", "Root_V4")
    stages <- stages[stages %in% all_stages]
    if (!length(stages)) stages <- all_stages[startsWith(all_stages, "Root")]
  } else {
    pref <- c("Root_VE", "Root_V1-V2", "Root_V4", "Shoot_VE-V2", "Shoot_V4-V8")
    stages <- c(pref[pref %in% all_stages], setdiff(all_stages, pref))
  }
  d <- d[d$stage %in% stages, , drop = FALSE]
  if (!nrow(d)) {
    .pf_canvas(0:1, 0:1)
    graphics::text(0.5, 0.5, paste("No significant pathways in", group_view))
    return(invisible(NULL))
  }
  dirs <- unique(as.character(d$direction))
  left_dir <- if ("B73" %in% dirs) "B73" else if ("Up" %in% dirs) "Up" else dirs[1L]
  right_dir <- if ("Y12" %in% dirs) "Y12" else if ("Down" %in% dirs) "Down" else setdiff(dirs, left_dir)[1L]
  left_lab <- if (identical(left_dir, "B73")) "B73-enriched" else paste0(left_dir, "-enriched")
  right_lab <- if (!is.na(right_dir) && identical(right_dir, "Y12")) "Y12-enriched" else if (!is.na(right_dir)) paste0(right_dir, "-enriched") else ""

  dl <- d[d$direction == left_dir, , drop = FALSE]
  dr <- if (!is.na(right_dir)) d[d$direction == right_dir, , drop = FALSE] else d[0, , drop = FALSE]

  if (identical(group_view, "Root") && !isTRUE(show_all)) {
    curated_l <- c("map00940", "map00040", "map00052", "map09110", "map00061")
    curated_r <- c("map00940", "map09109")
    if (any(dl$term %in% curated_l)) dl <- dl[dl$term %in% curated_l, , drop = FALSE]
    if (any(dr$term %in% curated_r)) dr <- dr[dr$term %in% curated_r, , drop = FALSE]
  }

  order_terms <- function(sub, pref) {
    if (!nrow(sub)) return(character(0))
    u <- unique(as.character(sub$term))
    rest <- setdiff(u, pref)
    if (length(rest)) {
      ord <- order(vapply(rest, function(k) min(sub$adjusted[sub$term == k]), numeric(1L)))
      rest <- rest[ord]
    }
    c(pref[pref %in% u], rest)
  }
  pref_l <- if (identical(group_view, "Shoot")) {
    c("map00040", "map00940", "map00052")
  } else {
    c("map00940", "map00040", "map00052", "map09110", "map00061")
  }
  pref_r <- if (identical(group_view, "Shoot")) {
    c("map00940", "map09109", "map00902", "map00480")
  } else {
    c("map00940", "map09109")
  }
  terms_l <- order_terms(dl, pref_l)
  terms_r <- order_terms(dr, pref_r)
  n_rows <- max(length(terms_l), length(terms_r), 1L)
  n_st <- length(stages)

  old <- graphics::par(mar = c(0.6, 0.4, 0.6, 0.6), xaxs = "i", yaxs = "i")
  on.exit(graphics::par(old), add = TRUE)
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 100), ylim = c(0, 100))

  # Main box coordinates
  bx0 <- 26; bx1 <- 98; by0 <- 11; by1 <- 91
  bmid <- (bx0 + bx1) / 2
  graphics::rect(bx0, by0, bx1, by1, border = "black", lwd = 1.2, col = "white")
  graphics::segments(bmid, by0, bmid, by1, col = "#B8C0C8", lty = 2, lwd = 0.9)
  graphics::text((bx0 + bmid) / 2, by1 + 4.2, left_lab, cex = 0.95, font = 1)
  if (nzchar(right_lab)) {
    graphics::text((bmid + bx1) / 2, by1 + 4.2, right_lab, cex = 0.95, font = 1)
  }

  # Stage x coordinates on left and right halves
  pad_x <- if (n_st <= 2L) 8.5 else 5.5
  xl <- seq(bx0 + pad_x, bmid - pad_x, length.out = n_st)
  xr <- seq(bmid + pad_x, bx1 - pad_x, length.out = n_st)
  st_lab <- if (group_view %in% c("Shoot", "Root")) sub("^[^_]+_", "", stages) else gsub("_", "\n", stages)
  for (i in seq_along(stages)) {
    graphics::segments(xl[i], by0, xl[i], by0 - 1.6, col = "black", lwd = 0.9)
    graphics::text(xl[i], by0 - 4.8, st_lab[i], cex = if (n_st > 3L) 0.68 else 0.85)
    graphics::segments(xr[i], by0, xr[i], by0 - 1.6, col = "black", lwd = 0.9)
    graphics::text(xr[i], by0 - 4.8, st_lab[i], cex = if (n_st > 3L) 0.68 else 0.85)
  }

  # Color palette (p.adjust: 0.00 dark blue -> 0.05 pale blue)
  pal <- grDevices::colorRampPalette(c("#084594", "#2171B5", "#6BAED6", "#C6DBEF", "#EFF3FF"))(101)
  col_of <- function(p) {
    idx <- 1L + round(100 * pmin(pmax(p, 0), 0.05) / 0.05)
    pal[idx]
  }
  cex_of <- function(cnt) {
    1.15 + 2.15 * sqrt(pmax(cnt, 1) / 40)
  }

  # Row y positions
  ys <- seq(by1 - 7.5, by0 + 13.0, length.out = n_rows)
  if (n_rows == 1L) ys <- (by0 + by1) / 2 + 4
  lbl_drop <- if (n_rows >= 5L) 7.6 else 9.2

  draw_half <- function(sub, terms, xs, xmid) {
    for (r_i in seq_along(terms)) {
      tm <- terms[r_i]
      rows <- sub[sub$term == tm, , drop = FALSE]
      y_pos <- ys[r_i]
      for (k in seq_len(nrow(rows))) {
        j <- match(rows$stage[k], stages)
        if (!is.na(j)) {
          graphics::points(xs[j], y_pos, pch = 16, col = col_of(rows$adjusted[k]),
                           cex = cex_of(rows$hits[k]))
        }
      }
      pw <- rows$pathway[1L]
      graphics::text(xmid, y_pos - lbl_drop, .pf_ora_short_label(tm, pw),
                     cex = if (n_rows >= 5L) 0.74 else 0.80, lineheight = 0.95)
    }
  }
  draw_half(dl, terms_l, xl, (bx0 + bmid) / 2)
  draw_half(dr, terms_r, xr, (bmid + bx1) / 2)

  # Left legend: Count
  graphics::text(11.5, 86, "Count", cex = 0.92, font = 1)
  cnts <- c(10, 20, 30, 40)
  cy <- c(77, 68, 59, 50)
  for (i in seq_along(cnts)) {
    graphics::points(7.2, cy[i], pch = 21, bg = "white", col = "black",
                     lwd = 1.0, cex = cex_of(cnts[i]))
    graphics::text(13.2, cy[i], as.character(cnts[i]), adj = 0, cex = 0.82)
  }

  # Left legend: p.adjust colorbar
  graphics::text(11.5, 41.5, "p.adjust", cex = 0.92, font = 1)
  cb_y0 <- 13; cb_y1 <- 36.5; cb_x0 <- 5.2; cb_x1 <- 10.6
  yy <- seq(cb_y0, cb_y1, length.out = 102)
  graphics::rect(cb_x0, yy[-102], cb_x1, yy[-1], col = pal, border = NA)
  graphics::rect(cb_x0, cb_y0, cb_x1, cb_y1, border = "black", lwd = 0.8)
  ticks <- seq(0, 0.05, by = 0.01)
  ty <- seq(cb_y0, cb_y1, length.out = length(ticks))
  graphics::text(cb_x1 + 1.8, ty, sprintf("%.2f", ticks), adj = 0, cex = 0.78)
  invisible(NULL)
}     

.pf_gsea_one <- function(rank_vec, metric_vec, es_curve, hit_ranks, stats_row,
                         stage_title, left_grp = "B73", right_grp = "Y12",
                         show_ylab = TRUE, show_xlab = TRUE) {
  n <- length(rank_vec)
  max_m <- max(abs(metric_vec), na.rm = TRUE)
  if (!is.finite(max_m) || max_m <= 0) max_m <- 1
  y_lim_top <- if (max_m > 7) 10 else 6
  strip_lo <- y_lim_top * 0.95
  strip_hi <- y_lim_top * 1.48

  # Top panel: Ranked metric + red-white-blue strip
  graphics::par(mar = c(0.4, if (show_ylab) 4.0 else 1.8, 2.0, 0.8),
                mgp = c(2.4, 0.6, 0), xaxs = "i", yaxs = "i")
  graphics::plot(NA, xlim = c(0, n), ylim = c(-y_lim_top * 1.15, strip_hi),
                 xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "o")
  grid_x <- seq(2500, n, by = 2500)
  if (length(grid_x)) graphics::abline(v = grid_x, col = "#E5E7EB", lwd = 0.7)
  y_ticks_top <- if (y_lim_top >= 10) c(-10, 0, 10) else c(-5, 0, 5)
  graphics::axis(2, at = y_ticks_top, las = 1, cex.axis = 0.82)
  graphics::axis(1, at = seq(0, n, by = 2500), labels = FALSE, tcl = -0.3)
  if (show_ylab) graphics::mtext("Ranked metric", side = 2, line = 2.6, cex = 0.85)
  graphics::mtext(stage_title, side = 3, line = 0.4, cex = 0.92)

  # Downsample metric for fast polygon rendering
  idx <- unique(round(seq(1, n, length.out = min(n, 800L))))
  mx <- rank_vec[idx]
  my <- pmin(pmax(metric_vec[idx], -y_lim_top * 1.1), strip_lo * 0.95)
  graphics::polygon(c(mx[1L], mx, mx[length(mx)]), c(0, my, 0),
                    col = "#BDBDBD", border = NA)
  graphics::abline(h = 0, col = "black", lwd = 0.9)

  # Red-white-blue gradient bar aligned to zero crossing
  zero_pos <- which(metric_vec <= 0)[1L]
  if (is.na(zero_pos)) zero_pos <- round(n / 2)
  nb <- 200L
  bx <- seq(0, n, length.out = nb + 1L)
  mid_x <- (bx[-1L] + bx[-(nb + 1L)]) / 2
  pos_pal <- grDevices::colorRampPalette(c("#D95338", "#F4A582", "#FFFFFF"))(101)
  neg_pal <- grDevices::colorRampPalette(c("#FFFFFF", "#92C5DE", "#2B7BBA"))(101)
  bar_cols <- vapply(mid_x, function(xx) {
    if (xx <= zero_pos) {
      f <- if (zero_pos > 1) xx / zero_pos else 1
      pos_pal[1L + round(100 * pmin(pmax(f, 0), 1))]
    } else {
      f <- if (n > zero_pos) (xx - zero_pos) / (n - zero_pos) else 1
      neg_pal[1L + round(100 * pmin(pmax(f, 0), 1))]
    }
  }, character(1L))
  graphics::rect(bx[-(nb + 1L)], strip_lo, bx[-1L], strip_hi, col = bar_cols, border = NA)
  graphics::box(lwd = 1.0)

  # Bottom panel: Running ES + hit ticks + stats
  es_min <- min(es_curve, 0, na.rm = TRUE)
  es_max <- max(es_curve, 0, na.rm = TRUE)
  if (es_min < -0.35 && es_max < 0.25) {
    yl <- c(-0.62, 0.28)
    yt <- c(-0.6, -0.4, -0.2, 0.0, 0.2)
    tick_h <- 0.09
  } else {
    pad <- max(abs(c(es_min, es_max)), 0.35)
    yl <- c(-max(0.45, pad * 1.25), max(0.42, pad * 1.35))
    yt <- pretty(yl, n = 5)
    tick_h <- diff(yl) * 0.10
  }
  graphics::par(mar = c(if (show_xlab) 3.4 else 1.4, if (show_ylab) 4.0 else 1.8, 0.3, 0.8),
                mgp = c(2.2, 0.6, 0), xaxs = "i", yaxs = "i")
  graphics::plot(NA, xlim = c(0, n), ylim = yl, xaxt = "n", yaxt = "n",
                 xlab = "", ylab = "", bty = "o")
  if (length(grid_x)) graphics::abline(v = grid_x, col = "#E5E7EB", lwd = 0.7)
  graphics::axis(2, at = yt, las = 1, cex.axis = 0.82)
  graphics::axis(1, at = seq(0, n, by = 2500), cex.axis = 0.82)
  if (show_ylab) graphics::mtext("Running ES", side = 2, line = 2.6, cex = 0.85)
  if (show_xlab) graphics::mtext("Rank in ordered gene list", side = 1, line = 2.2, cex = 0.85)

  graphics::abline(h = 0, col = "black", lwd = 0.8)
  if (length(hit_ranks)) {
    graphics::segments(hit_ranks, 0, hit_ranks, tick_h, col = "black", lwd = 0.65)
  }
  graphics::lines(rank_vec, es_curve, col = "#1B7A3D", lwd = 2.0)

  graphics::text(n * 0.03, yl[2L] - diff(yl) * 0.09, left_grp,
                 col = "#C0392B", font = 2, adj = 0, cex = 0.92)
  graphics::text(n * 0.97, yl[1L] + diff(yl) * 0.09, right_grp,
                 col = "#1F6FA8", font = 2, adj = 1, cex = 0.92)

  es_v <- as.numeric(stats_row$ES[1L])
  nes_v <- as.numeric(stats_row$NES[1L])
  p_v <- as.numeric(stats_row$P[1L])
  fmt_p <- if (!is.finite(p_v)) "NA" else if (p_v < 0.01) sprintf("%.4f", p_v) else if (p_v < 0.02) sprintf("%.4f", p_v) else sprintf("%.3f", p_v)
  stat_txt <- paste(
    sprintf("ES = %+.3f", es_v),
    sprintf("NES = %+.2f", nes_v),
    paste0("P = ", fmt_p),
    sep = "\n"
  )
  stat_txt <- gsub("= \\+-", "= -", stat_txt)
  if (es_v < 0) stat_txt <- sub("ES = \\+", "ES = ", stat_txt)
  if (nes_v < 0) stat_txt <- sub("NES = \\+", "NES = ", stat_txt)
  graphics::text(n * 0.03, yl[1L] + diff(yl) * 0.22, stat_txt,
                 adj = c(0, 0.5), cex = 0.84, lineheight = 1.15)
  graphics::box(lwd = 1.0)
}

.pf_gsea_pub <- function(d, pathway = NULL, stage = "Both") {
  r <- d$analysis_results
  gsea <- r$enrichment$GSEA
  if (is.null(gsea) || !length(gsea)) {
    .pf_canvas(0:1, 0:1)
    graphics::text(0.5, 0.5, "Run GSEA to display enrichment plots.")
    return(invisible(NULL))
  }
  avail_stages <- names(gsea)
  pref_stages <- c("Shoot_VE-V2", "Shoot_V4-V8")
  avail_stages <- c(pref_stages[pref_stages %in% avail_stages], setdiff(avail_stages, pref_stages))
  all_scores <- do.call(rbind, lapply(avail_stages, function(st) gsea[[st]]$scores))
  avail_terms <- unique(as.character(all_scores$term))
  pref_terms <- c("M00039", "M00137", "map00940")
  avail_terms <- c(pref_terms[pref_terms %in% avail_terms], setdiff(avail_terms, pref_terms))
  if (is.null(pathway) || !nzchar(pathway)){
  pathway <- if (length(avail_terms) > 1L) "ALL_6" else avail_terms[1L]
}
  terms_to_plot <- if (identical(pathway, "ALL_6")) avail_terms else intersect(pathway, avail_terms)
  if (!length(terms_to_plot)) terms_to_plot <- avail_terms[1L]

  stages_to_plot <- if (identical(stage, "Both") || identical(pathway, "ALL_6")) {
    avail_stages
  } else {
    intersect(stage, avail_stages)
  }
  if (!length(stages_to_plot)) stages_to_plot <- avail_stages

  term_names <- c(
    M00039 = "Monolignol biosynthesis",
    M00137 = "Flavanone biosynthesis",
    map00940 = "Phenylpropanoid biosynthesis"
  )
  get_metric <- function(st) {
    dep_tbl <- r$differential_analysis$tables[[st]]
    if (is.data.frame(dep_tbl) && all(c("ID", "logFC") %in% names(dep_tbl))) {
      fc <- stats::setNames(as.numeric(dep_tbl$logFC), as.character(dep_tbl$ID))
      o <- .pv_pub_order(fc)
      return(list(ids = names(fc)[o], metric = unname(fc[o])))
    }
    n_c <- nrow(gsea[[st]]$curves)
    list(ids = as.character(seq_len(n_c)), metric = seq(5, -5, length.out = n_c))
  }

  nr <- length(terms_to_plot)
  nc <- length(stages_to_plot)
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit({
    graphics::layout(1)
    graphics::par(old_par)
  }, add = TRUE)

  # Build layout matrix: each pathway row has 2 sub-rows (top metric + bottom ES)
  mat <- matrix(seq_len(2L * nr * nc), nrow = 2L * nr, ncol = nc, byrow = FALSE)
  # Reorder so each (term_row, stage_col) draws top then bottom consecutively
  idx <- 1L
  for (ri in seq_len(nr)) {
    for (ci in seq_len(nc)) {
      mat[2L * ri - 1L, ci] <- idx
      mat[2L * ri, ci] <- idx + 1L
      idx <- idx + 2L
    }
  }
  heights <- rep(c(0.30, 0.70), nr)
  graphics::layout(mat, heights = heights)
  graphics::par(oma = c(0.6, 0.4, if (nr == 1L) 2.2 else 0.8, 0.4))

  for (ri in seq_len(nr)) {
    tm <- terms_to_plot[ri]
    tm_title <- if (tm %in% names(term_names)) unname(term_names[tm]) else tm
    for (ci in seq_len(nc)) {
      st <- stages_to_plot[ci]
      g <- gsea[[st]]
      met <- get_metric(st)
      es_curve <- as.numeric(g$curves[[tm]])
      n <- length(es_curve)
      if (length(met$metric) != n) {
        met$metric <- seq(5, -5, length.out = n)
      }
      hits <- g$hits
      hit_ranks <- if (is.data.frame(hits) && nrow(hits)) {
        hits$rank[hits$term == tm]
      } else {
        integer(0)
      }
      st_row <- g$scores[g$scores$term == tm, , drop = FALSE]
      st_lab <- gsub("_", " ", st)
      if (nr > 1L) st_lab <- paste0(tm_title, " · ", st_lab)
      .pf_gsea_one(
        rank_vec = seq_len(n),
        metric_vec = met$metric,
        es_curve = es_curve,
        hit_ranks = hit_ranks,
        stats_row = st_row,
        stage_title = st_lab,
        left_grp = if (isTRUE(r$differential_analysis$legacy)) "B73" else "Up",
        right_grp = if (isTRUE(r$differential_analysis$legacy)) "Y12" else "Down",
        show_ylab = (ci == 1L),
        show_xlab = (ri == nr)
      )
    }
  }
  if (nr == 1L) {
    tm <- terms_to_plot[1L]
    tm_title <- if (tm %in% names(term_names)) unname(term_names[tm]) else tm
    graphics::mtext(tm_title, side = 3, outer = TRUE, font = 2, cex = 1.05, line = 0.4)
  }
  invisible(NULL)
}        
.pf_umap_ellipse <- function(x, y, level = 0.95) {
  if (length(x) < 3L) return(NULL)
  cc <- stats::cov(cbind(x, y))
  if (any(!is.finite(cc))) return(NULL)
  ev <- eigen(cc, symmetric = TRUE)
  ang <- seq(0, 2 * pi, length.out = 120L)
  rad <- sqrt(stats::qchisq(level, df = 2))
  pts <- t(ev$vectors %*% (t(cbind(cos(ang), sin(ang))) * sqrt(pmax(ev$values, 1e-8)) * rad))
  cbind(pts[, 1L] + mean(x), pts[, 2L] + mean(y))
}

.pf_umap_pub <- function(d, meta) {
  info <- meta[match(d$sample_id, meta$sample_id), , drop = FALSE]
  stage_order <- c("Root_VE", "Root_V1-V2", "Root_V4", "Shoot_VE-V2", "Shoot_V4-V8")
  stage_labels <- c(
    "Root_VE" = "Root VE",
    "Root_V1-V2" = "Root V1-V2",
    "Root_V4" = "Root V4",
    "Shoot_VE-V2" = "Shoot VE-V2",
    "Shoot_V4-V8" = "Shoot V4-V8"
  )
  stage_cols <- c(
    "Root_VE" = "#C94C38",
    "Root_V1-V2" = "#3B6291",
    "Root_V4" = "#46946A",
    "Shoot_VE-V2" = "#2A8E9D",
    "Shoot_V4-V8" = "#8A609C"
  )
  region_of <- function(st) {
    ifelse(st %in% c("Root_VE", "Root_V1-V2"), "Root_VE_V2",
      ifelse(st == "Root_V4", "Root_V4",
        ifelse(st == "Shoot_VE-V2", "Shoot_VE_V2", "Shoot_V4_V8")))
  }
  reg_fill <- c(
    "Root_VE_V2" = grDevices::adjustcolor("#F4C7BE", alpha.f = 0.32),
    "Root_V4" = grDevices::adjustcolor("#F5E6C8", alpha.f = 0.35),
    "Shoot_VE_V2" = grDevices::adjustcolor("#CBE8EC", alpha.f = 0.35),
    "Shoot_V4_V8" = grDevices::adjustcolor("#E3D4EA", alpha.f = 0.35)
  )
  reg_border <- c(
    "Root_VE_V2" = "#D99183",
    "Root_V4" = "#C9B17A",
    "Shoot_VE_V2" = "#79BAC4",
    "Shoot_V4_V8" = "#B393C2"
  )

  x <- as.numeric(d[[2L]])
  y <- as.numeric(d[[3L]])
  regs <- region_of(as.character(info$stage))
  el_list <- lapply(names(reg_fill), function(rg) {
    idx <- which(regs == rg)
    .pf_umap_ellipse(x[idx], y[idx], level = 0.95)
  })
  names(el_list) <- names(reg_fill)

  all_x <- c(x, unlist(lapply(el_list, function(e) if (!is.null(e)) e[, 1L])))
  all_y <- c(y, unlist(lapply(el_list, function(e) if (!is.null(e)) e[, 2L])))
  rx <- range(all_x, finite = TRUE)
  ry <- range(all_y, finite = TRUE)
  px <- diff(rx) * 0.14
  py <- diff(ry) * 0.12
  xlim <- c(rx[1L] - px, rx[2L] + px)
  ylim <- c(ry[1L] - py, ry[2L] + py)

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit({
    graphics::layout(1)
    graphics::par(old_par)
  }, add = TRUE)
  graphics::layout(matrix(c(1L, 2L), nrow = 1L), widths = c(0.27, 0.73))

  # Left panel: Accession + Tissue & stage legend
  graphics::par(mar = c(1, 0.4, 2.2, 0.2), xaxs = "i", yaxs = "i")
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 100), ylim = c(0, 100))
  graphics::text(6, 86, "Accession", adj = 0, font = 2, cex = 0.95)
  graphics::points(13, 77, pch = 16, col = "#1E293B", cex = 1.55)
  graphics::text(26, 77, "B73", adj = 0, cex = 0.9)
  graphics::points(13, 68, pch = 17, col = "#1E293B", cex = 1.45)
  graphics::text(26, 68, "Y12", adj = 0, cex = 0.9)
  graphics::segments(6, 60.5, 92, 60.5, col = "#D1D5DB", lty = 2, lwd = 0.9)
  graphics::text(6, 53, "Tissue & stage", adj = 0, font = 2, cex = 0.95)
  sy <- seq(44, 12, length.out = length(stage_order))
  for (i in seq_along(stage_order)) {
    st <- stage_order[i]
    graphics::points(13, sy[i], pch = 16, col = unname(stage_cols[st]), cex = 1.55)
    graphics::text(26, sy[i], unname(stage_labels[st]), adj = 0, cex = 0.88)
  }

  # Right panel: UMAP scatter with ellipses, grid, and group labels
  graphics::par(mar = c(3.8, 3.8, 2.2, 1.0), mgp = c(2.3, 0.65, 0))
  graphics::plot(NA, xlim = xlim, ylim = ylim, xlab = "UMAP 1", ylab = "UMAP 2",
                 main = "UMAP of sample proteomes", cex.main = 1.05, font.main = 1,
                 las = 1, bty = "o")
  graphics::grid(col = "#EAECEF", lty = 1, lwd = 0.7)
  for (rg in names(el_list)) {
    el <- el_list[[rg]]
    if (!is.null(el)) {
      graphics::polygon(el[, 1L], el[, 2L], col = reg_fill[rg],
                        border = reg_border[rg], lwd = 0.9)
    }
  }
  pch_v <- ifelse(info$genotype == "B73", 21L, 24L)
  bg_v <- unname(stage_cols[as.character(info$stage)])
  bg_v[is.na(bg_v)] <- "#64748B"
  graphics::points(x, y, pch = pch_v, bg = bg_v, col = "white", cex = 1.55, lwd = 0.9)

  # Direct non-overlapping stage labels with short leader segments
  for (st in stage_order) {
    idx <- which(info$stage == st)
    if (!length(idx)) next
    cx <- mean(x[idx]); cy <- mean(y[idx])
    off <- switch(st,
      "Root_VE" = c(-0.18 * diff(xlim), 0.14 * diff(ylim)),
      "Root_V1-V2" = c(-0.18 * diff(xlim), 0.10 * diff(ylim)),
      "Root_V4" = c(0.18 * diff(xlim), 0.14 * diff(ylim)),
      "Shoot_VE-V2" = c(0.18 * diff(xlim), -0.10 * diff(ylim)),
      "Shoot_V4-V8" = c(0.08 * diff(xlim), -0.15 * diff(ylim)),
      c(0, 0.10 * diff(ylim))
    )
    lx <- pmin(pmax(cx + off[1L], xlim[1L] + 0.10 * diff(xlim)), xlim[2L] - 0.10 * diff(xlim))
    ly <- pmin(pmax(cy + off[2L], ylim[1L] + 0.06 * diff(ylim)), ylim[2L] - 0.06 * diff(ylim))
    graphics::segments(cx, cy, lx, ly, col = "#334155", lwd = 0.85)
    graphics::text(lx, ly, unname(stage_labels[st]),
                   adj = if (lx < cx) c(1.05, 0.5) else c(-0.05, 0.5),
                   cex = 0.85, col = "#111827")
  }
  graphics::box(lwd = 1.0)
  invisible(NULL)
}
