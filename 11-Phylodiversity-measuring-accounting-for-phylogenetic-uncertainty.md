It is necessary to install the following software in order to reproduce this example:
· Clustal-omega (Sievers et al. 2011)
· Beast (Bouckaert et al. 2014)
Note that here the simplest scripts are provided. In practice, the scripts can include more information (e.g. number of threads, output directory and many other software-specific options).
````bash
workdir=”/home/mydir/Alberdi/” #define working directory
clustalo -i ${workdir}/otu.sequences.fasta -o ${workdir}/otu.sequences.aligned.fasta
````