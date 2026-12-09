# Gaussian log density, stable log sums and exact weighted moment matching.
logN <- function(X,mu,S) {
    R <- chol(S); P <- ncol(X)
    Y <- backsolve(R,t(sweep(X,2,mu,"-")),transpose=TRUE)
    -(P*log(2*pi)+2*sum(log(diag(R)))+colSums(Y^2))/2
}
logadd <- function(a,b) {
    hi <- pmax(a,b); lo <- pmin(a,b)
    ifelse(is.finite(hi),hi+log1p(exp(lo-hi)),hi)
}
logsumrow <- function(A) Reduce(logadd,lapply(seq_len(ncol(A)),function(k) A[,k]))
mergepars <- function(m1,m2,S1,S2,u) {
    list(mu=u*m1+(1-u)*m2,S=u*S1+(1-u)*S2+(u*(1-u))*tcrossprod(m1-m2))
}
