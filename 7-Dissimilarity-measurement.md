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