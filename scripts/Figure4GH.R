out <- "output"
dir.create(out,showWarnings=FALSE)
x <- read.csv("data/Metascape_112.csv",check.names=FALSE)
m <- read.csv("data/SPHK1_11_genes.csv")
ids <- setNames(as.character(m$Gene.ID),m$MyList)
genes <- strsplit(x$Hits,"|",fixed=TRUE)
stopifnot(nrow(m)==11,!anyDuplicated(m$MyList),
          all(m$MyList %in% read.csv("data/Intersection_328.csv")$gene),
          setequal(unlist(genes),m$MyList),
          all(vapply(genes,function(z) paste(ids[z],collapse="|"),"")==x$GeneID),
          all(lengths(genes)==x[["#GeneInGOAndHitList"]]),
          all(x$LogP < -2,lengths(genes)>=3,x$Enrichment>1.5))
stopifnot(nrow(x)==112,all(x$LogP<0),all(x[["#GeneInHitList"]]==11))
x$minus_log10_P <- -x$LogP
x$q <- 10^x[["Log(q-value)"]]
x <- x[order(x$LogP,tolower(x$GO),method="radix"),]
stopifnot(sum(x$Category=="GO Biological Processes")==52,sum(x$Category=="KEGG Pathway")==32)
pick <- function(cat) head(x[x$Category==cat,],10)
G <- pick("GO Biological Processes")
H <- pick("KEGG Pathway")
write.csv(rbind(G,H),"output/Top20.csv",row.names=FALSE)
write.csv(x,"output/All112.csv",row.names=FALSE)
# Check gene counts against the mapped symbols for each plotted term
panel <- function(d,id) {
  go <- id=="G"
  counts <- d[["#GeneInGOAndHitList"]]
  stopifnot(all(counts==lengths(strsplit(d$Hits,"|",fixed=TRUE))))
  cols <- if(go) c("#94C5DF","#74B3D8","#529FCE","#3182BD","#084594") else
                 c("#FC9272","#FB6A4A","#EF3B2C","#CB181D","#99000D")
  fills <- colorRampPalette(cols)(10)
  title <- if(go) "Top 10 GO Biological Processes" else "Top 10 KEGG Pathways Enrichment"
  labels <- vapply(d$Description,function(s) paste(strwrap(s,34),collapse="\n"),character(1))
  # Reversed positive axis: the origin is on the right.
  par(mai=c(.62,3.05,.79,.19),family="sans",xaxs="i",yaxs="i",las=1)
  plot.new()
  lim <- 1.055*max(d$minus_log10_P)
  plot.window(c(lim,0),c(.14,10.86))
  y <- 10:1
  rect(0,y-.40,d$minus_log10_P,y+.40,col=fills,border=NA)
  text(d$minus_log10_P-.10,y,paste(counts,"genes"),adj=c(0,.5),
       cex=.82,col=ifelse(1:10<=if(go) 5 else 4,"black","white"))
  text(lim*1.02,y,labels,adj=c(1,.5),xpd=NA,cex=.81)
  axis(1,at=0:floor(lim),mgp=c(2,.52,0),tcl=-.24,cex.axis=.9)
  axis(2,at=y,labels=FALSE,tcl=-.18)
  box(lwd=.85)
  mtext(expression(-log[10](italic(P)~"value")),1,line=1.86,cex=1)
  mtext(title,3,line=1.85,font=2,cex=1.06)
  mtext("(SPHK1 Interactors)",3,line=.60,font=2,cex=1.02)
  text(grconvertX(.015,"ndc","user"),grconvertY(.955,"ndc","user"),
       id,adj=c(0,.5),xpd=NA,cex=1.95)
}
for(id in c("G","H")){
  draw <- function() panel(if(id=="G") G else H,id)
  pdf(paste0("output/Figure4",id,".pdf"),width=8,height=6.15,useDingbats=FALSE)
  draw()
  dev.off()
  for(res in c(96,600)){
    png(paste0("output/Figure4",id,"_",res,".png"),width=8,height=6.15,units="in",res=res)
    draw()
    dev.off()
  }
}
