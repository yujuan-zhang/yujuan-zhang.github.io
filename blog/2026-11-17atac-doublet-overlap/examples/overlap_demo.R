# Artificial half-open fragment intervals, not real alignments or AMULET output.
a <- commandArgs(FALSE)
self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
cases <- list(Dispersed=data.frame(start=c(5,25,45,65),end=c(15,35,55,75)),
 Overlapping=data.frame(start=c(40,42,44,46),end=c(60,62,64,66)),
 Duplicated=data.frame(start=rep(40,4),end=rep(60,4)))
coverage <- function(d) sapply(0:99,function(x) sum(d$start<=x & x<d$end))
summary <- do.call(rbind,lapply(names(cases),function(n){
 d <- cases[[n]]; v <- coverage(d); u <- coverage(unique(d))
 data.frame(case=n,fragments=nrow(d),maximum_overlap=max(v),
            bases_above_two=sum(v>2),max_after_coordinate_dedup=max(u))}))
stopifnot(all(summary$fragments==4),identical(summary$maximum_overlap,c(1L,4L,4L)),
          summary$max_after_coordinate_dedup[3]==1)
write.csv(summary,file.path(root,'examples','results.csv'),row.names=FALSE)
write.csv(do.call(rbind,lapply(names(cases),function(n)cbind(case=n,cases[[n]]))),
          file.path(root,'examples','fragments.csv'),row.names=FALSE)
print(summary)
png(file.path(root,'figures','overlap.png'),width=1650,height=1000,res=150)
par(mfrow=c(3,2),mar=c(3,4,3,1),bg='#f4f7fb')
for(n in names(cases)) {
 d <- cases[[n]]
 plot(NA,xlim=c(0,100),ylim=c(.5,4.5),xlab='Position',ylab='Fragment',main=n,yaxt='n')
 axis(2,at=1:4)
 segments(d$start,1:4,d$end,1:4,col='#087f8c',lwd=5)
 plot(0:99,coverage(d),type='s',ylim=c(0,4.5),xlim=c(0,100),
      xlab='Position',ylab='Overlap count',main='Base-resolution coverage',col='#d98045',lwd=2)
 abline(h=2,lty=3,col='#718096')
}
dev.off()
