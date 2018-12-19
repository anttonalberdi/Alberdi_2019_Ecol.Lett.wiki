### Prepare data for iNEXT/iNextPD
Abundance-based rarefaction and extrapolation using iNEXT/iNextPD can be directly performed using an OTU table. Incidence-based analyses require the OTU table to be modified.

#### Modification for "incidence_raw"
Transform the OTU table to a binary format through replacing all >0 values by 1.
````R
diet.otutable1.inc.raw <- diet.otutable1
diet.otutable1.inc.raw[diet.otutable1.inc.raw != 0] <- 1
````
#### Modification for "incidence_freq"
Create a vector of decreasing incidence values preceded by the number of sampling units.
````R
diet.otutable1.inc.freq <- c(ncol(diet.otutable1),rev(sort(rowSums(diet.otutable1 != 0))))
diet.otutable1.inc.freq <- diet.otutable1.inc.freq[diet.otutable1.inc.freq > 0]}	
````