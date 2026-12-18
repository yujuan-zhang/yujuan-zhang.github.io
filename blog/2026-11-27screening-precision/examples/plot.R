# Original base-R plot; mirrors the synthetic Python exercise.
a <- commandArgs(trailingOnly=FALSE)
self <- sub('^--file=','',a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
png(file.path(root,'figures','exercise.png'),width=1500,height=900,res=150)
par(mar=c(6,6,5,2),bg='#f4f7fb')
prev <- 10^seq(-4,-.5,length.out=200)
precision <- .9*prev/(.9*prev+.01*(1-prev))
plot(prev,precision,type='l',log='x',lwd=3,col='#087f8c',ylim=c(0,1),
 xlab='Stipulated hit prevalence',ylab='Expected precision',main='Fixed sensitivity and FPR, changing precision')
points(c(.001,.1),.9*c(.001,.1)/(.9*c(.001,.1)+.01*(1-c(.001,.1))),pch=19,col='#d98045')
mtext('Constructed calculation; not experimental measurements',side=1,line=4.5,cex=.85)
dev.off()
