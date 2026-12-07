# Constructed counts and exact binomial tests, not mapped sequencing data.
a <- commandArgs(FALSE)
self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
p_observed <- function(pi,q_ref,q_alt) pi*q_ref/(pi*q_ref+(1-pi)*q_alt)
stopifnot(abs(p_observed(.5,.9,.6)-.6)<1e-12,
          abs(p_observed(.6,1,1)-.6)<1e-12)
n <- c(150,1500,15000)
k <- .6*n
b <- lapply(seq_along(n),function(i) binom.test(k[i],n[i],p=.5))
d <- data.frame(valid_fragments=n,reference_fragments=k,fraction=k/n,
 lower=sapply(b,function(z)z$conf.int[1]),upper=sapply(b,function(z)z$conf.int[2]),
 p_value=sapply(b,function(z)z$p.value))
write.csv(d,file.path(root,'examples','results.csv'),row.names=FALSE)
print(d)
png(file.path(root,'figures','bias.png'),width=1650,height=850,res=150)
par(mfrow=c(1,2),mar=c(5,5,4,2),bg='#f4f7fb')
plot(n,d$fraction,log='x',ylim=c(.45,.72),pch=19,col='#087f8c',
 xlab='Constructed retained fragments',ylab='Reference-allele fraction',
 main='More precision around a biased fraction')
arrows(n,d$lower,n,d$upper,angle=90,code=3,length=.07,col='#087f8c')
abline(h=.5,lty=2,col='#718096')
legend('topright',c('Observed fraction and exact 95% CI','Underlying fraction in bias scenario'),
 col=c('#087f8c','#718096'),pch=c(19,NA),lty=c(NA,2),bty='n',cex=.7)
plot(n,-log10(d$p_value),log='x',type='b',pch=19,col='#d98045',
 xlab='Constructed retained fragments',ylab='-log10(nominal binomial P)',
 main='Significance does not diagnose mapping bias')
dev.off()
