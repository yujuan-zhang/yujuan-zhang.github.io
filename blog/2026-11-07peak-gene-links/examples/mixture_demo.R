# Base R, deterministic synthetic data; no sequencing inputs or packages.
args <- commandArgs(FALSE)
self <- sub('^--file=', '', args[grepl('^--file=', args)])
root <- dirname(dirname(normalizePath(self)))
d <- data.frame(cell=paste0('cell',1:8), state=rep(c('A','B'),each=4),
                peak=c(1,2,3,4,11,12,13,14),
                rna=c(2,1,1,2,12,11,11,12))
d$peak_resid <- d$peak-ave(d$peak,d$state)
d$rna_resid <- d$rna-ave(d$rna,d$state)
r_all <- cor(d$peak,d$rna)
r_state <- sapply(split(d,d$state),function(z) cor(z$peak,z$rna))
r_resid <- cor(d$peak_resid,d$rna_resid)
stopifnot(r_all>0.95,all(abs(r_state)<1e-12),abs(r_resid)<1e-12)
# Law of total covariance, using population denominators throughout.
popcov <- function(x,y) mean((x-mean(x))*(y-mean(y)))
within <- mean(sapply(split(d,d$state),function(z) popcov(z$peak,z$rna)))
between <- popcov(ave(d$peak,d$state),ave(d$rna,d$state))
total <- popcov(d$peak,d$rna)
stopifnot(abs(total-within-between)<1e-12)
write.csv(d,file.path(root,'examples','synthetic_cells.csv'),row.names=FALSE)
summary <- data.frame(quantity=c('pooled_r','state_A_r','state_B_r','residual_r',
                                'total_cov','within_cov','between_cov'),
                      value=c(r_all,r_state,r_resid,total,within,between))
write.csv(summary,file.path(root,'examples','results.csv'),row.names=FALSE)
print(summary,row.names=FALSE)
png(file.path(root,'figures','pooled-vs-within.png'),width=1700,height=800,res=150)
par(mfrow=c(1,2),mar=c(5,5,5,2),bg='#f4f7fb',col.lab='#243447',col.axis='#243447')
cols <- c(A='#087f8c',B='#d98045')[d$state]
plot(d$peak,d$rna,pch=19,col=cols,cex=1.5,xlab='Synthetic peak signal',
     ylab='Synthetic RNA signal',main=sprintf('All cells: r = %.3f',r_all),xlim=c(0,15),ylim=c(0,14))
abline(lm(rna~peak,data=d),col='#526577',lty=2)
legend('topleft',c('State A','State B'),col=c('#087f8c','#d98045'),pch=19,bty='n')
plot(d$peak_resid,d$rna_resid,pch=1,col='#243447',cex=1.6,
     xlab='Peak minus state mean',ylab='RNA minus state mean',
     main=sprintf('After state centering: r = %.3f',r_resid),ylim=c(-1,1))
abline(h=0,v=0,col='#a9b4c1',lty=3)
mtext('A and B overlap at all four positions',side=3,line=.4,cex=.85)
dev.off()
