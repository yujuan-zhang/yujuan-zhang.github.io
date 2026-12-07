# Two exact teaching mechanisms; not sequencing measurements or TOBIAS output.
a <- commandArgs(FALSE)
self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
x <- -50:50
core <- abs(x)<=5
bias_A <- ifelse(core,.4,1)
protection_A <- rep(1,length(x))
bias_B <- rep(1,length(x))
protection_B <- ifelse(core,.4,1)
raw_A <- 50*bias_A*protection_A
raw_B <- 50*bias_B*protection_B
# Oracle division illustrates identifiability; not the TOBIAS correction algorithm.
adjusted_A <- raw_A/(50*bias_A)
adjusted_B <- raw_B/(50*bias_B)
stopifnot(identical(raw_A,raw_B),all(adjusted_A==1),
          all(adjusted_B[core]==.4))
score <- function(y) 1-mean(y[core])/mean(y[!core])
summary <- data.frame(scenario=c('bias_only','protection_only'),
                     raw_depletion=c(score(raw_A),score(raw_B)),
                     oracle_adjusted=c(score(adjusted_A),score(adjusted_B)))
stopifnot(all(abs(summary$raw_depletion-.6)<1e-12),
          abs(summary$oracle_adjusted[1])<1e-12)
write.csv(summary,file.path(root,'examples','results.csv'),row.names=FALSE)
write.csv(data.frame(position=x,bias_A,bias_B,raw_A,raw_B,adjusted_A,adjusted_B),
          file.path(root,'examples','profiles.csv'),row.names=FALSE)
print(summary)
png(file.path(root,'figures','footprint.png'),width=1700,height=800,res=150)
par(mfrow=c(1,2),mar=c(5,5,4,2),bg='#f4f7fb')
plot(x,raw_A,type='s',lwd=4,col='#087f8c',ylim=c(0,60),
 xlab='Position relative to motif center (bp)',ylab='Expected cuts (arbitrary units)',
 main='Identical raw valleys')
lines(x,raw_B,type='s',lwd=2,col='#d98045',lty=2)
legend('bottomleft',c('A: bias only','B: protection only'),
 col=c('#087f8c','#d98045'),lty=c(1,2),lwd=c(4,2),bty='n')
plot(x,adjusted_A,type='s',lwd=3,col='#087f8c',ylim=c(0,1.2),
 xlab='Position relative to motif center (bp)',ylab='Oracle-adjusted relative signal',
 main='Different known mechanisms')
lines(x,adjusted_B,type='s',lwd=3,col='#d98045',lty=2)
legend('bottomleft',c('A: known bias removed','B: residual protection'),
 col=c('#087f8c','#d98045'),lty=c(1,2),lwd=3,bty='n')
dev.off()
