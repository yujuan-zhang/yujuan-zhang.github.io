# Deterministic geometry, not molecular data or a WNN implementation.
a <- commandArgs(FALSE)
self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- dirname(dirname(normalizePath(self)))
rna <- c(0,.1,.2,.3,10,10.1,10.2,10.3)
atac <- c(0,10,.1,10.1,.2,10.2,.3,10.3)
knn <- function(x,k=3) {
  d <- as.matrix(dist(x)); diag(d) <- Inf
  t(apply(d,1,function(v) order(v)[seq_len(k)]))
}
a <- knn(rna); b <- knn(atac)
jaccard <- function(a,b) sapply(seq_len(nrow(a)),function(i)
  length(intersect(a[i,],b[i,]))/length(union(a[i,],b[i,])))
j <- jaccard(a,b)
stopifnot(all(abs(j-.2)<1e-12),all(jaccard(a,a)==1))
result <- data.frame(cell=paste0('cell',1:8),rna=rna,atac=atac,
 rna_neighbors=apply(a,1,paste,collapse=';'),
 atac_neighbors=apply(b,1,paste,collapse=';'),jaccard=j)
write.csv(result,file.path(root,'examples','results.csv'),row.names=FALSE)
print(result)
png(file.path(root,'figures','neighbors.png'),width=1600,height=850,res=150)
par(mar=c(7,5,4,2),bg='#f4f7fb')
plot(rna,atac,pch=21,bg=ifelse(rna<5,'#087f8c','#d98045'),cex=1.6,
 xlim=c(-1,12),ylim=c(-1,12),xlab='Synthetic RNA coordinate',
 ylab='Synthetic ATAC coordinate',main='Two modalities, two valid neighborhood partitions')
text(rna,atac,labels=1:8,pos=ifelse(seq_along(rna)%%2==1,1,3),cex=.9)
abline(h=5,v=5,lty=3,col='#8794a4')
mtext('Numbers identify cells; coordinates are constructed, not sequencing measurements',side=1,line=5,cex=.85)
dev.off()
