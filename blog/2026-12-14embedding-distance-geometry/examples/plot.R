# Original base-R plot; mirrors the synthetic Python exercise.
a <- commandArgs(trailingOnly=FALSE)
self <- sub('^--file=','',a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
png(file.path(root,'figures','exercise.png'),width=1500,height=900,res=150)
par(mar=c(6,6,5,2),bg='#f4f7fb')
plot(NA,xlim=c(-.2,11),ylim=c(-.5,2),xlab='Embedding dimension 1',
 ylab='Embedding dimension 2',main='Length and direction select different neighbors')
points(c(1,10,.8),c(0,0,.2),pch=c(19,17,15),col=c('#243447','#087f8c','#d98045'),cex=1.5)
segments(c(0,0,0),c(0,0,0),c(1,10,.8),c(0,0,.2),lty=c(1,2,3),col=c('#243447','#087f8c','#d98045'))
text(c(1,10,.8),c(-.15,-.15,.4),c('Query','Candidate A','Candidate B'),cex=.9)
mtext('Constructed calculation; not experimental measurements',side=1,line=4.5,cex=.85)
dev.off()
