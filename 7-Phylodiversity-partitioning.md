### Basic function alpha.phylodiv
The calculation of alpha phylodiversity requires four types of information:
````R
x = a 0-1 normalised OTU table (samples as columns and OTUs as rows)
w = vector of weighing factors (even w=c(0.2,0.2,0.2,0.2,0.2); uneven w=c(0.3,0.3,0.1,0.1,0.2))
q = the order of diversity (q=>0)
t = an ultrametric phylogenetic tree of class phylo
````
Alpha phylodiversity from Chiu et al. 2014, eq. 8a
````R
alpha.phylodiv <- function(x,w,t,q){
if (q==1) {q=0.99999}
wj <- w
N <- ncol(x)
Li <- t$edge.length
ltips <- sapply(t$edge[, 2], function(node) geiger::tips(t, node))
aij <- matrix(unlist(lapply(ltips, function(TipVector) colSums(x[TipVector,]))), ncol = N, byrow = TRUE)
aij.wj <- sweep(aij, 2, wj, "*")
T <- sum(sweep(aij.wj, 1, Li, "*"))
L <- matrix(rep(Li, N), ncol = N)
wm <-  matrix(rep(wj, length(Li)), ncol = N,byrow=TRUE)
i <-  which(aij > 0)
phylodiv <- sum(L[i] * (aij[i]*wm[i]/T)^q)^(1/(1 - q))/N
return(phylodiv)
}
````
### Basic function gamma.phylodiv
Gamma phylodiversity from Chiu et al. 2014, eq. 7a
````R
gamma.phylodiv <- function(x,w,t,q){
if (q==1) {q=0.99999}
wj <- w
N <- ncol(x)
Li <- t$edge.length
ltips <- sapply(t$edge[, 2], function(node) geiger::tips(t, node))
aij <- matrix(unlist(lapply(ltips, function(TipVector) colSums(x[TipVector,]))), ncol = N, byrow = TRUE)
aij.wj <- sweep(aij, 2, wj, "*")
ai <- rowSums(aij.wj)
T <- sum(sweep(aij.wj, 1, Li, "*"))
L <- matrix(rep(Li, N), ncol = N)
wm <-  matrix(rep(wj, length(Li)), ncol = N, byrow=TRUE)
phylodiv <- sum(Li * (ai/T)^q)^(1/(1 - q))
return(phylodiv)
}
````
### Calculation of beta diversity
Diversity partitioning based on Hill numbers follows the multiplicative definition: qDᵧ = qDα x qDß. Hence, beta phylodiversity can be obtained from the division between the gamma and the alpha phylodiversities. 
````R
even.weights <- rep(1/ncol(diet.otutable1.norm),ncol(diet.otutable1.norm)) 
alpha <- alpha.phylodiv(diet.otutable1.norm,even.weights,diet.tree,1)
gamma <- gamma.phylodiv(diet.otutable1.norm,even.weights,diet.tree,1)
beta <- gamma/alpha
````