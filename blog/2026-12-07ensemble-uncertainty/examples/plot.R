# Original base-R plot; mirrors the synthetic Python exercise.
a <- commandArgs(trailingOnly=FALSE)
self <- sub('^--file=','',a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
png(file.path(root,'figures','exercise.png'),width=1500,height=900,res=150)
par(mar=c(6,6,5,2),bg='#f4f7fb')
parts <- rbind(c(.25,.09),c(0,.16))
barplot(parts,col=c('#087f8c','#d98045'),border=NA,ylim=c(0,.33),
 names.arg=c('Both models at 0.5','Models at 0.1 and 0.9'),
 ylab='Predictive variance',main='Equal total uncertainty, different decomposition')
legend('topright',c('Within-model Bernoulli term','Between-model variance'),
 fill=c('#087f8c','#d98045'),bty='n',cex=.85)
mtext('Constructed calculation; not experimental measurements',side=1,line=4.5,cex=.85)
dev.off()
