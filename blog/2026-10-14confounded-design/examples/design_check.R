# Base-R checks only: no DESeq2 analysis is performed.
meta <- data.frame(
  batch = factor(c("A", "A", "A", "B", "B", "B"), levels=c("A", "B")),
  condition = factor(c("control", "control", "control", "treated", "treated", "treated"),
                     levels=c("control", "treated"))
)
X <- model.matrix(~ batch + condition, data=meta)
print(X)
stopifnot(qr(X)$rank == 2L, ncol(X) == 3L)
print(table(meta$batch, meta$condition))
meta_balanced <- data.frame(
  batch = factor(rep(c("A", "B"), each=4), levels=c("A", "B")),
  condition = factor(rep(c("control", "control", "treated", "treated"), 2),
                     levels=c("control", "treated"))
)
Z <- model.matrix(~ batch + condition, data=meta_balanced)
stopifnot(qr(Z)$rank == ncol(Z), nrow(Z) > ncol(Z))
print(table(meta_balanced$batch, meta_balanced$condition))
cat("Confounded rank:", qr(X)$rank, "Balanced rank:", qr(Z)$rank, "\n")
cat("R version:", R.version.string, "\n")
