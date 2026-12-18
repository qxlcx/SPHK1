# Run from the repository root. The FerrDb list is already cleaned.
out <- "output"
dir.create(out,showWarnings=FALSE)
f <- function(x) file.path(out,x)
key <- function(x) toupper(trimws(as.character(x)))
b <- read.csv("data/FerrDb_2899.csv",colClasses="character",na.strings="")
d <- read.csv("data/DEG_2396.csv",na.strings="")
stopifnot(all(abs(d$logFC)>1,d$adj.P.Val<.05),
          all(d$significance==ifelse(d$logFC>0,"Up","Down")),sum(d$logFC>0)==657)
RCD <- key(b$Gene)
DEG <- key(d$gene)
stopifnot(!anyNA(c(RCD, DEG)), all(nzchar(c(RCD, DEG))),
          !anyDuplicated(RCD), !anyDuplicated(DEG))
common <- intersect(DEG, RCD)
stopifnot(length(RCD)==2899,length(DEG)==2396,length(common)==328)
hit <- d[DEG %in% common, ]
expected <- read.csv("data/Intersection_328.csv",na.strings="")
rownames(hit) <- NULL
stopifnot(isTRUE(all.equal(hit,expected,tolerance=1e-9)))
sets <- list(Intersection=hit,DEG_only=d[!DEG %in% RCD,],
             RCD_only=b[!RCD %in% DEG,,drop=FALSE])
for(n in names(sets)) write.csv(sets[[n]],f(paste0(n,".csv")),row.names=FALSE)
stopifnot(sum(hit$logFC>0)==95)
print(table(hit$significance))
counts <- c(length(setdiff(DEG, RCD)), length(common),
            length(setdiff(RCD, DEG)))
print(counts)
draw <- function() {
  par(mar = rep(0, 4), family = "sans")
  plot.new()
  plot.window(c(-1.88, 1.88), c(-1.13, 1.43), asp = 1,
              xaxs = "i", yaxs = "i")
  cols <- c("#22699A", "#B05522")
  symbols(c(-0.69, 0.69), c(0, 0), circles = c(1, 1),
          inches = FALSE, add = TRUE, lwd = 2, fg = cols,
          bg = adjustcolor(c("#58ACDF", "#F5AA65"), alpha.f = 0.53))
  text(c(-0.92, 0.92), 1.18,
       c("Tumor-vs-Normal DEGs", "FerrDb V3"), col = cols, font = 2, cex = 1.10)
  text(c(-0.91, 0, 0.91), 0, counts, font = 2, cex = 1.6, col = "#15283C")
}
pdf(f("Figure4B.pdf"), width = 7.52, height = 5.12, useDingbats = FALSE)
draw()
dev.off()
png(f("Figure4B.png"), width = 7.52, height = 5.12, units = "in", res = 600)
draw()
dev.off()
