# Original base-R plot; mirrors the synthetic Python exercise.
a <- commandArgs(trailingOnly=FALSE)
self <- sub('^--file=','',a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
png(file.path(root,'figures','exercise.png'),width=1500,height=900,res=150)
par(mar=c(6,6,5,2),bg='#f4f7fb')
pt <- seq(.01,.99,length.out=200)
plot(pt,-log(pt),type='l',lwd=3,col='#087f8c',xlab='Probability of true class',
 ylab='Loss',main='Focal loss changes which errors dominate')
lines(pt,-(1-pt)^2*log(pt),lwd=3,col='#d98045')
legend('topright',c('Cross-entropy','Focal, gamma = 2'),col=c('#087f8c','#d98045'),lty=1,lwd=3,bty='n')
mtext('Constructed calculation; not experimental measurements',side=1,line=4.5,cex=.85)
dev.off()
