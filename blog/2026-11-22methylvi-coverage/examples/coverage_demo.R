# Independent beta-binomial conjugacy teaching example, NOT MethylVI.
a <- commandArgs(FALSE)
self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
d <- data.frame(case=c('Unobserved','Observed zero','Sparse 50%','Deep 50%'),
                mc=c(0,0,1,50),cov=c(0,10,2,100))
stopifnot(all(d$mc>=0),all(d$mc<=d$cov),all(d$cov==floor(d$cov)))
d$raw_fraction <- ifelse(d$cov>0,d$mc/d$cov,NA_real_)
d$a <- 1+d$mc; d$b <- 1+d$cov-d$mc
# Uniform prior for each separate example. Empty case stays exactly the prior.
d$posterior_mean <- d$a/(d$a+d$b)
d$lower <- qbeta(.025,d$a,d$b); d$upper <- qbeta(.975,d$a,d$b)
stopifnot(is.na(d$raw_fraction[1]),d$raw_fraction[2]==0,
          d$raw_fraction[3]==d$raw_fraction[4],
          d$upper[3]-d$lower[3]>d$upper[4]-d$lower[4])
write.csv(d,file.path(root,'examples','results.csv'),row.names=FALSE)
print(d)
png(file.path(root,'figures','coverage.png'),width=1500,height=850,res=150)
par(mar=c(7,5,4,2),bg='#f4f7fb')
plot(1:4,d$posterior_mean,ylim=c(0,1),xlim=c(.5,4.5),pch=c(1,19,19,19),
 col=c('#718096',rep('#087f8c',3)),xaxt='n',xlab='',ylab='Hypothetical methylation probability',
 main='The same fraction is not the same amount of evidence')
arrows(1:4,d$lower,1:4,d$upper,angle=90,code=3,length=.08,col=c('#718096',rep('#087f8c',3)))
axis(1,at=1:4,labels=paste0(d$case,'
',d$mc,'/',d$cov),cex.axis=.85)
mtext('Independent Beta(1,1) priors; central 95% posterior intervals. Empty case = prior only.',side=1,line=5,cex=.85)
dev.off()
