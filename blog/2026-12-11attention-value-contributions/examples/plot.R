# Base R plot of the accompanying executed, synthetic Python calculation.
a <- commandArgs(trailingOnly=FALSE)
self <- sub('^--file=','',a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
d <- read.csv(file.path(root,'examples','metrics.csv'),check.names=FALSE)
axis_label <- readLines(file.path(root,'examples','axis.txt'),warn=FALSE)
png(file.path(root,'figures','exercise.png'),width=1500,height=900,res=150)
par(mar=c(9,6,4,2),bg='#f4f7fb',col.lab='#243447',col.axis='#243447')
labels <- gsub('_',' ',d$label,fixed=TRUE)
labels <- vapply(labels,function(x) paste(strwrap(x,width=19),collapse='\n'),character(1))
lo <- min(0,min(d$value)); hi <- max(d$value)
pad <- max(.05,(hi-lo)*.25)
barplot(d$value,names.arg=labels,col=rep(c('#087f8c','#d98045','#6855a6','#73936f'),length.out=nrow(d)),
 border=NA,ylim=c(lo,hi+pad),ylab=axis_label,cex.names=.8,
 main='Attention coefficients are not complete contributions')
abline(h=0,col='#718096')
mtext('Constructed inputs; exact or numerical calculation; no experimental measurements',side=1,line=7,cex=.8)
dev.off()
