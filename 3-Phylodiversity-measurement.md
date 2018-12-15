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
Li <- t$edge.length #Get branch lengths
ltips <- sapply(t$edge[, 2], function(node) geiger::tips(t, node)) #List the names of the OTUs descended from each branch
ai <- unlist(lapply(ltips, function(TipVector) sum(x[TipVector]))) #Sum relative abundances of OTUs descended from each branch
T <- sum(Li * ai) #Get total depth
Li <- Li[ai != 0] #Remove 0 values
ai <- ai[ai != 0] #Remove 0 values
phylodiv <- sum(Li/T * ai^q)^(1/(1-q)) #Compute the phylodiversity
return(phylodiv)
}
````
To run it for a single sample i (vector of relative abundances summing 1). It is necessary the vector to contain the OTU names, so that the link between the OTU relative abundances and the phylogenetic tree tips is established.
````R
i=1
q=1
t=diet.tree
otu.vector <- diet.otutable1.norm[,i]
names(otu.vector) <- rownames(diet.otutable1.norm) #assign OTU names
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
### Examples of different orders of diversity
In the following phylogenetic Hill numbers are measured directly using the hill.phylodiv function and transformed from diversity indices. Although the visualisation format might differ, the results of the different approaches are identical.

Hill number of order 0 (q=0)
````R
#Using hill.phylodiv function
for (i in c(1:ncol(diet.otutable1.norm))){
otu.vector <- diet.otutable1.norm[,i]
names(otu.vector) <- rownames(diet.otutable1.norm)
print(c(colnames(diet.otutable1.norm)[i],hill.phylodiv(otu.vector,0,diet.tree)))
}
#
````
Hill number of order 1 (q=1)
````R
#Using hill.phylodiv function
for (i in c(1:ncol(diet.otutable1.norm))){
otu.vector <- diet.otutable1.norm[,i]
names(otu.vector) <- rownames(diet.otutable1.norm)
print(c(colnames(diet.otutable1.norm)[i],hill.phylodiv(otu.vector,1,diet.tree)))
}
# 
````
Hill number of order 2 (q=2)
````R
#Using hill.phylodiv function
for (i in c(1:ncol(diet.otutable1.norm))){
otu.vector <- diet.otutable1.norm[,i]
names(otu.vector) <- rownames(diet.otutable1.norm)
print(c(colnames(diet.otutable1.norm)[i],hill.phylodiv(otu.vector,2,diet.tree)))
}
#
````