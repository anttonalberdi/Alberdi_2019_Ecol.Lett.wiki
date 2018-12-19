### Install and load libraries/packages
To run all the examples shown in this wiki, it is necessary to install the following R packages:

````R
install.packages("vegan")
install.packages("entropart")
install.packages("ape")
install.packages("ade4")
install.packages("ggplot2")
install.packages("iNEXT")
install.packages("iNextPD")
````
Once the libraries/packages are installed, they need to be loaded into the session.

````R
library(vegan)
library(entropart)
library(ape)
library(ade4)
library(ggplot2)
library(iNEXT)
library(iNextPD)
````
### Set working directory
It is always helpful to define a working local directory in which input and output data files are stored. This wiki assumes that all data files are stored in the working directory.
````R
setwd("/home/mydir/Alberdi/")
````
### Load and visualise data
We will now load all the data files needed to run these examples.
````R
# Load processed bat diet OTU table. The OTU table is comprised of individual samples (40 columns) and OTUs (363 rows).
diet.otutable1 <- read.table("diet.otutable1.txt", header=TRUE, row.names=1)
head(diet.otutable1)
ncol(diet.otutable1)
nrow(diet.otutable1)
# Load phylogenetic tree(s) of OTUs detected in the bat diet. The .tree file contains a single consensus tree, while the .trees file contains 100 trees sampled from a Bayesian MCMC chain.
diet.tree <- read.nexus("diet.tree")
class(diet.tree) #class phylo
diet.trees <- read.nexus("diet.trees")
class(diet.trees) #class multiphylo
# Check that the OTU names in the OTU table and the tip names in the phylogenetic tree are identical.
identical(sort(rownames(diet.otutable1)),sort(diet.tree$tip.label))
````
### Normalise OTU table
The computation of Hill numbers requires to input relative abundance values, as the sum of relative abundances needs to equal the unity. Hence, the sequence count values must be transformed to the range 0-1. 
````R
colSums(diet.otutable1)
#divide the value in each cell by the sum of its corresponding column
diet.otutable1.norm <- sweep(diet.otutable1, 2, colSums(diet.otutable1), FUN="/")
colSums(diet.otutable1.norm)
````