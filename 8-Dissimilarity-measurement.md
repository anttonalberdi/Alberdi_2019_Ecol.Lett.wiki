### Transformations to obtain similarity coefficients from beta diversities

````R
#Sørensen-type overlap 
CqN <- ((1/beta)^(qvalue-1) - (1/N)^(qvalue-1)) / (1 - (1/N)^(qvalue-1))
#Jaccard-type overlap 
UqN <- ((1/beta)^(1-qvalue) - (1/N)^(1-qvalue)) / (1 - (1/N)^(1-qvalue))
#Sørensen-type turnover-complement 
VqN <- (N - beta)/(N-1)
#Jaccard-type turnover-complement 
SqN <- ((1/beta) - 1/N)/(1-1/N)
````
### Example: measuring similarity and dissimilarity from beta phylodiversity
````R
q=1
#Diversity partitioning
if (q==1) {q=0.99999}
even.weights <- rep(1/ncol(diet.otutable1.norm),ncol(diet.otutable1.norm)) 
alpha <- alpha.phylodiv(diet.otutable1.norm,even.weights,diet.tree,q)
gamma <- gamma.phylodiv(diet.otutable1.norm,even.weights,diet.tree,q)
beta <- gamma/alpha
N <- ncol(diet.otutable1.norm)

#Sørensen-type overlap (Similarity CqN and dissimilarity 1_CqN)
CqN <- ((1/beta)^(q-1) - (1/N)^(q-1)) / (1 - (1/N)^(q-1))
1_CqN <- 1 - CqN
#Jaccard-type overlap (Similarity UqN and dissimilarity 1_UqN)
UqN <- ((1/beta)^(1-q) - (1/N)^(1-q)) / (1 - (1/N)^(1-q))
1_UqN <- 1 - UqN
#Sørensen-type turnover-complement (Similarity VqN and dissimilarity 1_VqN)
VqN <- (N - beta)/(N-1)
1_VqN <- 1 - VqN
#Jaccard-type turnover-complement (Similarity SqN and dissimilarity 1_SqN)
SqN <- ((1/beta) - 1/N)/(1-1/N)
1_SqN <- 1 - SqN
````