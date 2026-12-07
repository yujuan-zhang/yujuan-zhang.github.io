# Base R: plot the calculated teaching values, not experimental data.
args <- commandArgs(trailingOnly = FALSE)
self <- sub('^--file=', '', args[grepl('^--file=', args)])
root <- dirname(dirname(normalizePath(self)))
# Recalculate independently from the article's count table.
x <- rbind(c(40,10),c(40,10),c(10,40),c(10,40))
e <- outer(rowSums(x)/sum(x), colSums(x))
d <- (x-e)/e
values <- cbind(d[1,], d[1,]-d[2,], d[1,]-d[3,])
stopifnot(all(values[,2]==0), all(abs(values[,3]-c(1.2,-1.2))<1e-12))
png(file.path(root,'figures','deviations.png'), width=1500,height=850,res=150)
par(mar=c(5,5,5,2),bg='#f4f7fb',fg='#243447',col.axis='#243447',col.lab='#243447')
barplot(values,beside=TRUE,col=c('#087f8c','#d98045'),border=NA,
 names.arg=c('Raw deviation','Comparable control','Wrong control'),
 ylim=c(-1.5,1.5),ylab='Deviation (not Z-score)',
 main='Same motif counts, different reference')
abline(h=0,col='#718096')
legend('topright',legend=c('Cell 1','Cell 2'),fill=c('#087f8c','#d98045'),bty='n')
mtext('Synthetic four-peak calculation; hand-selected controls',side=1,line=3.5,cex=.9)
dev.off()
