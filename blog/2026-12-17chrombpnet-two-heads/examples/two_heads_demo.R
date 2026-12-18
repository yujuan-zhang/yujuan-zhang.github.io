# Constructed output distributions; no sequence model was loaded.
a <- commandArgs(FALSE)
self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
p <- c(.4,.1,.1,.4); q <- c(.1,.4,.4,.1)
jsd <- function(p,q) {
 stopifnot(all(p>=0),all(q>=0),abs(sum(p)-1)<1e-12,abs(sum(q)-1)<1e-12)
 m <- (p+q)/2
 kl <- function(x,y) sum(x[x>0]*log2(x[x>0]/y[x>0]))
 (kl(p,m)+kl(q,m))/2
}
out <- data.frame(case=c('Profile change','Count change'),
 ref_total=c(100,100),alt_total=c(100,200),
 log2_count_fold=c(0,1),jsd_bits=c(jsd(p,q),jsd(p,p)))
stopifnot(out$jsd_bits[1]>.27,out$jsd_bits[2]==0,
 abs(sum(100*p)-sum(100*q))<1e-12)
write.csv(out,file.path(root,'examples','results.csv'),row.names=FALSE)
write.csv(data.frame(bin=1:4,ref=100*p,alt_profile=100*q,alt_count=200*p),
          file.path(root,'examples','expected_counts.csv'),row.names=FALSE)
print(out)
png(file.path(root,'figures','two-heads.png'),width=1700,height=850,res=150)
par(mfrow=c(1,2),mar=c(5,5,5,2),bg='#f4f7fb')
for(i in 1:2) {
 alt <- if(i==1) 100*q else 200*p
 barplot(rbind(100*p,alt),beside=TRUE,col=c('#087f8c','#d98045'),border=NA,
 names.arg=paste('Bin',1:4),ylim=c(0,100),ylab='Expected count (teaching units)',
 main=c('Redistribute cuts, retain total','Double total, retain shape')[i])
 legend('topright',c('Reference','Alternative'),fill=c('#087f8c','#d98045'),bty='n')
 mtext(sprintf('log2 count fold = %g; profile JSD = %.3f bits',
 out$log2_count_fold[i],out$jsd_bits[i]),side=3,line=.4,cex=.85)
}
dev.off()
