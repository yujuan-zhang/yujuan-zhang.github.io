# Deterministic normalization example, not experimental data. Base R only.
a <- commandArgs(FALSE)
self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
d <- data.frame(sample=c('A_reference','B_stable_standard','B_half_standard'),
                target=c(100,50,50),host=c(10000,5000,5000),
                standard=c(100,100,50))
d$cpm <- d$target/d$host*1e6
d$target_per_standard <- d$target/d$standard
d$cpm_fold <- d$cpm/d$cpm[1]
d$standard_fold <- d$target_per_standard/d$target_per_standard[1]
stopifnot(all(d$cpm_fold==1),identical(d$standard_fold,c(1,.5,1)))
write.csv(d,file.path(root,'examples','results.csv'),row.names=FALSE)
print(d)
png(file.path(root,'figures','normalization.png'),width=1500,height=850,res=150)
par(mar=c(7,5,5,2),bg='#f4f7fb')
barplot(rbind(d$cpm_fold,d$standard_fold),beside=TRUE,
 names.arg=c('Reference','Half target, stable standard','Half target, half standard'),
 col=c('#087f8c','#d98045'),border=NA,ylim=c(0,1.4),
 ylab='Relative normalized signal',main='A denominator can preserve or hide a change',cex.names=.8)
abline(h=1,lty=3,col='#718096')
legend('topright',c('Host-total normalized','Standard normalized'),
 fill=c('#087f8c','#d98045'),bty='n')
mtext('Synthetic arithmetic; no experimental abundance was measured',side=1,line=5,cex=.85)
dev.off()
