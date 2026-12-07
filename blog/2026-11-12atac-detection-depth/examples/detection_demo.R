# Analytic Poisson teaching model, not fitted scATAC data. Base R only.
a <- commandArgs(FALSE)
self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
d <- seq(0.1,100,length.out=500)
p_rare <- -expm1(-d*0.01)
p_common <- -expm1(-d*0.1)
ratio <- p_common/p_rare
out <- data.frame(depth=d,p_rare=p_rare,p_common=p_common,
                  common_to_rare_detection_ratio=ratio)
write.csv(out,file.path(root,'examples','detection_curve.csv'),row.names=FALSE)
check <- data.frame(depth=c(1,10,100))
check$p_rare <- -expm1(-check$depth*.01)
check$p_common <- -expm1(-check$depth*.1)
check$ratio <- check$p_common/check$p_rare
stopifnot(all(diff(check$ratio)<0), abs(check$ratio[1]-9.563919)<1e-5,
          all(p_common>=p_rare),all(p_common<1))
write.csv(check,file.path(root,'examples','results.csv'),row.names=FALSE)
print(check,digits=5)
png(file.path(root,'figures','detection.png'),width=1700,height=800,res=150)
par(mfrow=c(1,2),mar=c(5,5,4,2),bg='#f4f7fb')
matplot(d,cbind(p_rare,p_common),type='l',lty=1,lwd=3,
 col=c('#087f8c','#d98045'),log='x',xlab='Relative sampling exposure d',
 ylab='Probability of a nonzero count',main='Same biology, different detection')
legend('topleft',c('Rare: rate 0.01','Common: rate 0.1'),
 col=c('#087f8c','#d98045'),lty=1,lwd=3,bty='n')
plot(d,ratio,type='l',log='x',lwd=3,col='#6855a6',ylim=c(1,10.5),
 xlab='Relative sampling exposure d',ylab='Common / rare detection probability',
 main='Binarization changes relative weights')
abline(h=10,lty=2,col='#718096')
legend('bottomleft',c('Binary detection ratio','Underlying count-rate ratio = 10'),
 col=c('#6855a6','#718096'),lty=c(1,2),bty='n')
dev.off()
