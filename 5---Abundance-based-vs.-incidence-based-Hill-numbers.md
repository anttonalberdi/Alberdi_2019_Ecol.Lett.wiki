Hill numbers of different orders of diversity for an entire system comprised of multiple subsystems (=samples) can be calculated using abundance and incidence approaches.

### Abundance-based
The relative OTU abundances of subsystems are summed and divided by the number of subsystems to obtain a vector of averaged relative OTU abundances that sum to 1, from which Hill numbers are calculated.  
````R
system.vector.abun <- rowSums(diet.otutable1.norm)/ncol(diet.otutable1.norm)
hill.div(system.vector.abun,0)
hill.div(system.vector.abun,1)
hill.div(system.vector.abun,2)
#These values correspond to gamma diversity with even weights (defined later in this tutorial)
even.weights <- rep(1/ncol(diet.otutable1.norm),ncol(diet.otutable1.norm)) 
gamma.div(diet.otutable1.norm,even.weights,0)
gamma.div(diet.otutable1.norm,even.weights,1)
gamma.div(diet.otutable1.norm,even.weights,2)
````
### Incidence-based
The number of subsystems in which each OTU is present is calculated and then divided by the total number of incidences to obtain a vector of relative incidence values of OTUs that sum to 1, from which Hill numbers are calculated. 
````R
system.vector.inci <- rowSums(diet.otutable1.norm != 0)/sum(rowSums(diet.otutable1.norm != 0))
hill.div(system.vector.inci,0)
hill.div(system.vector.inci,1)
hill.div(system.vector.inci,2)
````
