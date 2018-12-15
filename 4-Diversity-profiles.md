### Basic function hill.profile
Create custom function hill.profile to create diversity profiles based on Hill numbers.
````R
x = a vector of relative abundances suming 1
q = a vector containing sequential q values (e.g. q=c(0,0.5,1,1.5,2,2.5,3,3.5)) (optional)
t = an ultrametric phylogenetic tree of class phylo (optional)
````
If the t (tree) argument is used, the output is a phylodiversity profile.
````R
hill.profile <- function(x,q,t){
if(missing(q)) {q= seq(from = 0, to = 5, by = (0.1))} #generate q-value sequence vector if missing

profile <- c()
for (qi in q){
if(qi==1){qi=0.99999}
     if(missing(t)){ #Compute Hill numbers if tree is missing
        div.value <- hill.div(x,qi)
        }else{ #Compute phylogenetic Hill numbers if tree is inputed
        div.value <- hill.phylodiv(x,qi,t)
    }
profile <- c(profile,div.value)
}
plot(profile, xaxt="n", type="l", xlab = "Order of diversity", ylab = "Effective number of OTUs")
axis(1,at=1:length(q),labels=as.character(q))
}
````
To run it for a single sample i (vector of relative abundances summing 1):
````R
i=1
q=seq(from = 0, to = 5, by = (0.1))
t=diet.tree
otu.vector <- diet.otutable1.norm[,i]
names(otu.vector) <- rownames(diet.otutable1.norm)
hill.profile(otu.vector,q) # Hill numbers
hill.profile(otu.vector,q,t) # Phylogenetic Hill numbers
````