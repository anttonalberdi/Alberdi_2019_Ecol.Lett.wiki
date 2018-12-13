### Basic functions alpha.div
Hill numbers alpha diversity can be calculated using two approaches that yield an identical result. Both approaches enable weighting subsystems and require three types of information:
````R
x = a 0-1 normalised OTU table (samples as columns and OTUs as rows)
w = vector of weighing factors (even w=c(0.2,0.2,0.2,0.2,0.2); uneven w=c(0.3,0.3,0.1,0.1,0.2))
q = the order of diversity (q=>0)
````
Alpha diversity from Jost 2007, eq. 11a
````R
alpha.div <- function(x,w,q){
if (q==1) {q=0.99999}
pi.q <- x^q
pi.q[!x] <- 0
div <- (sum(colSums(pi.q) * (w^q)) / sum(w^q))^(1/(1-q))
return(div)
}
````
Alpha diversity from Chiu et al. 2014, eq. 6a
````R
alpha.div <- function(x,w,q){
if (q==1) {q=0.99999}
pi.w <- sweep(x,2,w,"*")
pi.w.q <- pi.w^q
pi.w.q[!x] <- 0
N <- length(w)
div <- sum(rowSums(pi.w.q))^(1/(1-q))/N
return(div)
}
````
### Basic function gamma.div
Gamma diversity from Chao et al. 2012, eq. 18 and Chiu et al. 2014; eq. 5b
````R
gamma.div <- function(x,w,q){
if (q==1) {q=0.99999}
pi.w <- sweep(x,2,w,"*")
div <- sum(rowSums(pi.w)^q)^(1/(1-q))
return(div)
}
````
### Calculation of beta diversity
Diversity partitioning based on Hill numbers follows the multiplicative definition: qDᵧ = qDα x qDß. Hence, true beta diversity can be obtained from the division between the gamma and the alpha diversities. 
````R
even.weights <- rep(1/ncol(diet.otutable1.norm),ncol(diet.otutable1.norm)) 
alpha <- alpha.div(diet.otutable1.norm,even.weights,1)
gamma <- gamma.div(diet.otutable1.norm,even.weights,1)
beta <- gamma/alpha
````