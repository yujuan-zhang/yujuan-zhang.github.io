# Constructed probabilities and counts, not cPeaks data or peak-caller output.
a <- commandArgs(FALSE)
self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
f <- .01; rare <- .3; common <- .001
pooled <- f*rare+(1-f)*common
x <- rbind(shared=c(1,1,1,1),rare_region=c(0,0,1,1))
colnames(x) <- paste0('cell',1:4)
full_dist <- as.matrix(dist(t(x)))[1,3]
reduced_dist <- as.matrix(dist(t(x['shared',,drop=FALSE])))[1,3]
stopifnot(abs(pooled-.00399)<1e-12,full_dist==1,reduced_dist==0)
write.csv(x,file.path(root,'examples','constructed_matrix.csv'))
write.csv(data.frame(rare_fraction=f,rare_probability=rare,
 common_probability=common,pooled_probability=pooled,
 distance_with_row=full_dist,distance_without_row=reduced_dist),
 file.path(root,'examples','results.csv'),row.names=FALSE)
png(file.path(root,'figures','features.png'),width=1650,height=850,res=150)
par(mfrow=c(1,2),mar=c(5,6,4,2),bg='#f4f7fb')
barplot(c(pooled,rare),names.arg=c('All cells pooled','Rare cells only'),
 col=c('#d98045','#087f8c'),ylim=c(0,.35),ylab='Constructed detection probability',
 main='A rare-state signal is diluted')
image(1:4,1:2,t(x[2:1,,drop=FALSE]),col=c('#e0e7ef','#087f8c'),
 axes=FALSE,xlab='Constructed cells',ylab='',main='An omitted row cannot distinguish cells')
axis(1,at=1:4,labels=colnames(x)); axis(2,at=1:2,labels=c('Rare region','Shared'),las=2)
box()
dev.off()
cat('Pooled probability:',pooled,'; distance with row:',full_dist,
 '; distance without row:',reduced_dist,'
')
