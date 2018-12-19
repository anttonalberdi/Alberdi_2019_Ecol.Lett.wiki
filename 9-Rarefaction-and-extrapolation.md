### Prepare data for iNEXT/iNextPD
Abundance-based rarefaction and extrapolation using iNEXT/iNextPD can be directly performed using an OTU table. Incidence-based analyses require the OTU table to be modified.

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
diet.otutable1.inc.freq <- diet.otutable1.inc.freq[diet.otutable1.inc.freq > 0]}	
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
#Abundance of one sample

#Incidence_raw of the whole data set

#Incidence_freq of the whole data set

````
### Run iNextPD
For more information visit:
https://github.com/JohnsonHsieh/iNextPD
````R
#Abundance of one sample

#Incidence_raw of the whole data set


````