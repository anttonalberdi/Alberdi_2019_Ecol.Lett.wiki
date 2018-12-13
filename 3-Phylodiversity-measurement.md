### Basic function hill.phylodiv
Create custom function hill.phylodiv to compute phylogenetic Hill numbers. The function is based on the phylogenetics Hill numbers equation (Chao et al. 2010), and it requires to input three types of information:
````R
x = a vector of relative abundances suming 1
q = the order of diversity (>=0)
t = an ultrametric phylogenetic tree of class phylo
````
If the introduced order of diversity is q=1, the function automatically modifies the value to 0.99999 so that the diversity value corresponding to the limit of the unity (practically identical) is outputted.
````R
hill.phylodiv <- function(x,q,t){
if(q==1){q=0.99999}
Li <- t$edge.length
ltips <- sapply(t$edge[, 2], function(node) geiger::tips(t, node))
ai <- unlist(lapply(ltips, function(TipVector) sum(x[TipVector])))
T <- sum(Li * ai)
Li <- Li[ai != 0]
ai <- ai[ai != 0]
phylodiv <- sum(Li/T * ai^q)^(1/(1-q))
return(phylodiv)
}
````
To run it for a single sample i (vector of relative abundances summing 1):
````R
i=1
q=1
t=diet.tree
otu.vector <- diet.otutable1.norm[,i]
names(otu.vector) <- rownames(diet.otutable1.norm)
hill.phylodiv(otu.vector,q,t)
````
To run it over the whole OTU table:
````R
q=1
t=diet.tree
for (i in c(1:ncol(diet.otutable1.norm))){
otu.vector <- diet.otutable1.norm[,i]
names(otu.vector) <- rownames(diet.otutable1.norm)
print(hill.phylodiv(otu.vector,q,t))
}
````