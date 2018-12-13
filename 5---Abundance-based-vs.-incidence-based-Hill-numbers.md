Hill numbers of different orders of diversity for an entire system comprised of multiple subsystems (=samples) can be calculated using abundance (= gamma diversity) and incidence approaches.

### Abundance-based
````R
system.vector.abun <- rowSums(diet.otutable1.norm)/ncol(diet.otutable1.norm)
hill.div(system.vector.abun,0)
hill.div(system.vector.abun,1)
hill.div(system.vector.abun,2)
#These values correspond to gamma diversity with even weights
even.weights <- rep(1/ncol(diet.otutable1.norm),ncol(diet.otutable1.norm)) 
gamma.div(diet.otutable1.norm,even.weights,0)
gamma.div(diet.otutable1.norm,even.weights,1)
gamma.div(diet.otutable1.norm,even.weights,2)
````
### Incidence-based
````R
system.vector.inci <- rowSums(diet.otutable1.norm != 0)/sum(rowSums(diet.otutable1.norm != 0))
hill.div(system.vector.inci,0)
hill.div(system.vector.inci,1)
hill.div(system.vector.inci,2)
````
