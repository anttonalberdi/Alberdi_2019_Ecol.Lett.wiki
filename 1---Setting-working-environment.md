### Install and load libraries/packages
To run all the examples shown in this wiki, it is necessary to install the following R packages:

````R
install.packages("vegan")
install.packages("entropart")
install.packages("ape")
install.packages("ggplot2")
install.packages("iNEXT")
install.packages("iNextPD")
````
Once the libraries/packages are installed, they need to be loaded into the session.

````R
library(vegan)
library(entropart)
library(ape)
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
We will now load all the data files needed to run this examples.
````R
# Load processed bat diet OTU table
diet.otutable1 <- read.table("diet.otutable1.txt", header=TRUE, row.names=1)
head(diet.otutable1)
ncol(diet.otutable1)
nrow(diet.otutable1)
````