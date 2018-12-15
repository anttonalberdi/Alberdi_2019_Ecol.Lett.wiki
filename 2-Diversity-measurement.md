### Basic function hill.div
Create custom function hill.div to compute Hill numbers. The function is based on the Hill numbers equation (Jost 2006), and it requires to input two types of information:
````R
x = a vector of relative abundances suming 1
q = the order of diversity (>=0)
````
If the introduced order of diversity is q=1, the function automatically modifies the value to 0.99999 so that the diversity value corresponding to the limit of the unity, which is practically identical, is outputted.
````R
hill.div <- function(x,q){ 
if(q==1){q=0.99999} 
pi <- x[x!=0] 
div <- sum(pi^q)^(1/(1-q))
return(div) 
}
````
To run it for a single sample i (vector of relative abundances summing 1):
````R
i=1 #sample 1 (first column of the OTU table)
q=1
otu.vector <- diet.otutable1.norm[,i] #subset the i-th column of the OTU table
hill.div(otu.vector,q)
````
To run it over the whole OTU table:
````R
q=1
for (i in c(1:ncol(diet.otutable1.norm))){
print(hill.div(diet.otutable1.norm[,i],q))
}
````
### Examples of different orders of diversity
In the following Hill numbers are measured directly using the hill.div function and transformed from diversity indices. Although the visualisation format might differ, the results of the different approaches are identical.

Hill number of order 0 (q=0)
````R
#Using hill.div function (print sample name and Hill number in each row)
for (i in c(1:ncol(diet.otutable1.norm))){
print(c(colnames(diet.otutable1.norm)[i],hill.div(diet.otutable1.norm[,i],0)))
}
#Using custom script
apply(diet.otutable1.norm, 2, function(c)sum(c!=0))
````
Hill number of order 1 (q=1)
````R
#Using hill.div function (print sample name and Hill number in each row)
for (i in c(1:ncol(diet.otutable1.norm))){
print(c(colnames(diet.otutable1.norm)[i],hill.div(diet.otutable1.norm[,i],1)))
}
#Taking the exponential of the Shannon index (vegan) 
exp(vegan::diversity(t(diet.otutable1.norm), index="shannon"))
````
Hill number of order 2 (q=2)
````R
#Using hill.div function (print sample name and Hill number in each row)
for (i in c(1:ncol(diet.otutable1.norm))){
print(c(colnames(diet.otutable1.norm)[i],hill.div(diet.otutable1.norm[,i],2)))
}
#Taking the multiplicative inverse of the Simpson index (vegan) 
1/(1-(vegan::diversity(t(diet.otutable1.norm), index="simpson")))
````