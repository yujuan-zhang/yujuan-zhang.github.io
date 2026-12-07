# Exact induction-phase ODE solutions, not fitted cells or scVelo output.
a <- commandArgs(FALSE)
self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
trajectory <- function(t,alpha,beta,gamma) {
 stopifnot(beta!=gamma)
 u <- alpha/beta*(1-exp(-beta*t))
 s <- alpha*((1-exp(-gamma*t))/gamma-
             (exp(-beta*t)-exp(-gamma*t))/(gamma-beta))
 data.frame(t=t,u=u,s=s,velocity=beta*u-gamma*s)
}
slow <- trajectory(seq(0,6,length.out=301),4,1,.5)
fast <- trajectory(slow$t/10,40,10,5)
stopifnot(max(abs(slow$u-fast$u))<1e-12,
          max(abs(slow$s-fast$s))<1e-12,
          max(abs(fast$velocity-10*slow$velocity))<1e-11)
write.csv(data.frame(slow_time=slow$t,fast_time=fast$t,u=slow$u,s=slow$s,
                    slow_velocity=slow$velocity,fast_velocity=fast$velocity),
          file.path(root,'examples','results.csv'),row.names=FALSE)
png(file.path(root,'figures','clock.png'),width=1700,height=850,res=150)
par(mfrow=c(1,2),mar=c(5,5,4,2),bg='#f4f7fb')
plot(slow$s,slow$u,type='l',lwd=4,col='#087f8c',
 xlab='Spliced RNA s',ylab='Unspliced RNA u',main='Same phase trajectory')
lines(fast$s,fast$u,col='#d98045',lty=2,lwd=2)
legend('bottomright',c('Rates 4, 1, 0.5','All rates multiplied by 10'),
 col=c('#087f8c','#d98045'),lty=c(1,2),lwd=2,bty='n',cex=.8)
plot(slow$t,slow$s,type='l',lwd=3,col='#087f8c',xlab='Hypothetical physical time',
 ylab='Spliced RNA s',main='Different clocks')
lines(fast$t,fast$s,col='#d98045',lty=2,lwd=3)
legend('bottomright',c('Slow: time 0 to 6','Fast: time 0 to 0.6'),
 col=c('#087f8c','#d98045'),lty=c(1,2),lwd=2,bty='n')
dev.off()
cat('Identical states; fast time = slow time / 10; fast velocity = 10 x slow velocity.
')
