### Prepare data for iNEXT/iNextPD
Abundance-based rarefaction and extrapolation using iNEXT/iNextPD can be directly performed using an OTU table. In the following examples analyse abundance-based rarefaction and extrapolation is performed for a single sample, and incidence-based analysis for the whole system

#### Modification for "abundance"
````R
#Subset the OTU table and 
diet.otutable1.MSc5.abun <- diet.otutable1[,5]
#Add the OTU names (necessary for iNextPD)
names(diet.otutable1.MSc5.abun) <- rownames(diet.otutable1)
````
#### Modification for "incidence_raw"
Transform the OTU table to a binary format through replacing all >0 values by 1.
````R
#create a copy of the OTU table
diet.otutable1.inc.raw <- diet.otutable1
#replace >0 values by 1
diet.otutable1.inc.raw[diet.otutable1.inc.raw != 0] <- 1
````
#### Modification for "incidence_freq"
Create a vector of decreasing incidence values preceded by the number of sampling units.
````R
#create vector
diet.otutable1.inc.freq <- c(ncol(diet.otutable1),rev(sort(rowSums(diet.otutable1 != 0))))
#remove zeros
diet.otutable1.inc.freq <- diet.otutable1.inc.freq[diet.otutable1.inc.freq > 0]	
````
#### Modification of the phylogeny
iNextPD requires the phylogenetic tree to be in 'phylog' format. As in our examples the phylogenetic tree is a 'phylo' object, it needs to be transformed. This can be done using the following 'phylo.to.phylog' function.
````R
#Declare the function
phylo.to.phylog<-function(tree){
    #subfunction to create a newick tree from the phylo object obtained from: http://blog.phytools.org/2011/07/writing-phylo-object-to-newick-string.html
    phylo.to.newick<-function(tree){
      tree<-reorder.phylo(tree,"cladewise")
      n<-length(tree$tip)
      string<-vector(); string[1]<-"("; j<-2
      for(i in 1:nrow(tree$edge)){
        if(tree$edge[i,2]<=n){ 
          string[j]<-tree$tip.label[tree$edge[i,2]]; j<-j+1
          if(!is.null(tree$edge.length)){
            string[j]<-paste(c(":",round(tree$edge.length[i],10)), collapse="") 
            j<-j+1
          }
          v<-which(tree$edge[,1]==tree$edge[i,1]); k<-i
          while(length(v)>0&&k==v[length(v)]){
            string[j]<-")"; j<-j+1
            w<-which(tree$edge[,2]==tree$edge[k,1])
            if(!is.null(tree$edge.length)){
              string[j]<-paste(c(":",round(tree$edge.length[w],10)), collapse="")
              j<-j+1
            }
            v<-which(tree$edge[,1]==tree$edge[w,1]); k<-w 
          } 
          string[j]<-","; j<-j+1
        } else if(tree$edge[i,2]>=n){
          string[j]<-"("; j<-j+1
        }
      }
      if(is.null(tree$edge.length)) string<-c(string[1:(length(string)-1)], ";")
      else string<-c(string[1:(length(string)-2)],";")
      string<-paste(string,collapse="")
      return(string)
    }
       
#run the 'phylo.to.newick' subfunction
newick <- phylo.to.newick(tree)  
#run the 'newick2phylog' subfunction
phylog <- ade4::newick2phylog(newick)
return(phylog)
}

#Run the function
diet.tree.phylog <- phylo.to.phylog(diet.tree)
````
### Run iNEXT
For more information visit:
https://github.com/JohnsonHsieh/iNEXT
````R
#Abundance of one sample (rather slow due to the high number of sequences)
inext.abun <- iNEXT(diet.otutable1.MSc5.abun, q=1, datatype="abundance")
#Incidence_raw of the whole data set (fast)
inext.inc.raw <- iNEXT(diet.otutable1.inc.raw, q=1, datatype="incidence_raw")
#Incidence_freq of the whole data set (fast, it yields the same results as 'incidence_raw')
inext.inc.freq <- iNEXT(diet.otutable1.inc.freq, q=1, datatype="incidence_freq")

#Plot the three results
ggiNEXT(inext.abun)
ggiNEXT(inext.inc.raw)
ggiNEXT(inext.inc.freq)

````
### Run iNextPD
For more information visit:
https://github.com/JohnsonHsieh/iNextPD
````R
#Abundance of one sample
inextpd.abun <- iNextPD(diet.otutable1.MSc5.abun, q=1, datatype="abundance",phy=diet.tree.phylog,labels=names(diet.otutable1.MSc5.abun),size=c(1,500,1000,1500,2000,2500,3000,3500,4000,4500,5000,5500,6000,6500,7000,7500,8000,8500,9000,9500,10000,10500,11000,11500,12000,12500,13000,13500,14000,14500,15000))

#Incidence_raw of the whole data set
inextpd.inc.raw <- iNextPD(diet.otutable1.inc.raw, q=1, datatype="incidence_raw",phy=diet.tree.phylog,labels=rownames(diet.otutable1),size=c(1,5,10,15,20,25,30,35,40,45,50,55,60,65,70,75,80,85,90,95,100))

#Plot the two results
ggiNEXT(inextpd.abun)
ggiNEXT(inextpd.inc.raw)
````