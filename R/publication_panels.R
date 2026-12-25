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

.pf_corr_colors <- function(r) {
  # The paper scale saturates below -0.5. Never truncate the exported values.
  ramp <- grDevices::colorRamp(c("#80B8CF","#B2DAE8","#FFFFFF","#FCE6D9",
                                 "#F6CBBA","#E19782"))
  rgb <- ramp(stats::approx(c(-.5,-.25,0,.375,.625,1),seq(0,1,length.out=6),
                             xout=as.vector(r),rule=2)$y)
  grDevices::rgb(rgb, maxColorValue=255)
}

.pf_corr <- function(m, panel_label = "J") {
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
  graphics::rect(xs[j],ys[i],xs[j+1],ys[i+1],col=.pf_corr_colors(m),border=NA)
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
  label(159,79,"Pearson r")
  key <- seq(268,717,length.out=257)
  graphics::rect(key[-257],69,key[-1]+.1,91,border=NA,
                 col=.pf_corr_colors(seq(-.5,1,length.out=256)))
  graphics::rect(268,69,717,91,border="#475569",lwd=3*scale*96)
  at <- seq(268,717,length.out=4)
  line(at,61,at,69)
  label(at,40,c("-0.5","0.0","0.5","1.0"))
}

.pf_corr_pdf <- function(path, m, panel_label = "J") {
  grDevices::pdf(path,width=66/25.4,height=66/25.4*680/772,
                 pointsize=7,useDingbats=FALSE,title="Fig4J_Pearson")
  on.exit(grDevices::dev.off())
  .pf_corr(m, panel_label = panel_label)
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
