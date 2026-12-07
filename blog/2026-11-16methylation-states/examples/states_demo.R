# Constructed modification calls, not bisulfite or nanopore observations.
a <- commandArgs(FALSE)
self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
d <- data.frame(sample=c('A','B'),m=c(50,20),h=c(10,40),canonical=c(40,40))
d$valid <- d$m+d$h+d$canonical
d$combined <- (d$m+d$h)/d$valid
d$m_fraction <- d$m/d$valid
d$h_fraction <- d$h/d$valid
stopifnot(all(d$combined==.6),identical(d$m_fraction,c(.5,.2)))
# Same underlying table A, but selectively discard 20 m and 5 h calls.
f <- c(m=30,h=5,canonical=40)
filtered_combined <- sum(f[c('m','h')])/sum(f)
stopifnot(abs(filtered_combined-35/75)<1e-12)
write.csv(d,file.path(root,'examples','results.csv'),row.names=FALSE)
write.csv(data.frame(retained_valid=sum(f),retained_modified=sum(f[c('m','h')]),
                    fraction=filtered_combined),
          file.path(root,'examples','filtering_example.csv'),row.names=FALSE)
print(d); print(filtered_combined)
png(file.path(root,'figures','states.png'),width=1500,height=850,res=150)
par(mar=c(6,5,4,2),bg='#f4f7fb')
barplot(rbind(d$m_fraction,d$h_fraction,d$canonical/d$valid),
 names.arg=d$sample,col=c('#087f8c','#d98045','#cdd6e1'),border=NA,
 ylab='Fraction of valid calls',ylim=c(0,1.25),main='Same combined signal, different chemical states')
legend('topright',c('5mC','5hmC','Canonical C'),
 fill=c('#087f8c','#d98045','#cdd6e1'),bty='n',horiz=TRUE)
abline(h=.6,lty=3,col='#718096')
mtext('Synthetic calls: 100 per sample; combined 5mC + 5hmC = 60% in both',side=1,line=4,cex=.9)
dev.off()
