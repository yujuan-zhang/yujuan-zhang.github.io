# Invented Bayes factors; single-signal enumeration, not a coloc package run.
a <- commandArgs(FALSE)
self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
posterior <- function(b1,b2,p1=1e-4,p2=1e-4,p12=1e-5) {
 stopifnot(length(b1)==length(b2),all(b1>0),all(b2>0))
 same <- sum(b1*b2)
 # Enumerate different variant pairs directly to avoid subtractive cancellation.
 different <- sum(outer(b1,b2)[row(outer(b1,b2))!=col(outer(b1,b2))])
 w <- c(H0=1,H1=p1*sum(b1),H2=p2*sum(b2),
        H3=p1*p2*different,H4=p12*same)
 w/sum(w)
}
b1 <- c(1e8,1,1)
same <- posterior(b1,c(1e8,1,1))
different <- posterior(b1,c(1,1e8,1))
stopifnot(same['H4']>.99,different['H3']>.99,
          abs(sum(same)-1)<1e-12)
result <- rbind(same_variant=same,different_variants=different)
write.csv(result,file.path(root,'examples','results.csv'))
write.csv(data.frame(variant=paste0('v',1:3),trait1=b1,
 trait2_same=c(1e8,1,1),trait2_different=c(1,1e8,1)),
 file.path(root,'examples','invented_bayes_factors.csv'),row.names=FALSE)
print(result,digits=5)
png(file.path(root,'figures','hypotheses.png'),width=1500,height=850,res=150)
par(mar=c(6,5,4,2),bg='#f4f7fb')
barplot(t(result),names.arg=c('Concentrated at same variant','Concentrated at distinct variants'),
 col=c('#dce3eb','#97b9c4','#adcbbb','#d98045','#087f8c'),border=NA,
 ylim=c(0,1.25),ylab='Posterior under the stated toy model',
 main='Both traits associated: shared and distinct signals differ',cex.names=.85)
legend('top',legend=colnames(result),fill=c('#dce3eb','#97b9c4','#adcbbb','#d98045','#087f8c'),
 horiz=TRUE,bty='n')
mtext('Invented Bayes factors, three variants, fixed priors; not TenK10K results',side=1,line=4,cex=.85)
dev.off()
