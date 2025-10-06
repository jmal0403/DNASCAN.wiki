# _DNA Sequence Contamination ANalyzer (DNASCAN)_
Author: John Stephen Malamon, PhD
<br>
Date: October 7, 2024 

# Table of contents
* [Introduction](#Introduction)
* [Overview](#Overview)
* [Getting-Started](#Getting-Started)
* [Demonstration 1](#Demonstration-1)
* [Demonstration 2](#Demonstration-2)
* [Conclusions](#Conclusions)

## Introduction:

Previously, I introduced DNAnamer, a generalized N-gram frequency analysis framework for the supervised classification of DNA sequences. Please see the following link for more information: https://github.com/jmal0403/DNAnamer.

**To cite DNAnamer, please use:** 

<font size="2">*Malamon JS. DNA N-gram analysis framework (DNAnamer): A generalized N-gram frequency analysis framework for the supervised classification of DNA sequences. Heliyon. 2024 Aug 24;10(17):e36914. doi: 10.1016/j.heliyon.2024.e36914. PMID: 39281454; PMCID: PMC11399624.*
</font>
  
### DNAnamer
I previously introduced DNAnamer, a novel stochastic modeling and N-gram frequency analysis framework designed for the supervised classification and identification of cross-species DNA sequences. Because DNAnamer was able to accurately (>99%) and reliably identify species-specific DNA segments as small as 40kb in length, I hypothesized that this framework would be ideal for developing an efficient and sensitive analysis toolkit for identifying biological DNA contaminants.The sources and downstream effects of biological DNA contamination are widespread and well-documented, presenting a host of challenges in the analysis of human and non-human DNA sequences. Bacterial contaminants have been noted to significantly affect a variety of human DNA studies, resulting in the miscalling of population variants and genotypes, false estimations of genetic variability, and the detection of thousands of spurious protein structures

## Overview:

DNASCAN is a fast and efficient algorithm designed for detecting biological contaminants within source DNA sequence. For consistency, reference (REF) will be used to refer to source DNA and mutant (MUT) will be used to refer to contaminated DNA. DNASCAN works off of minimal information (sequence only)  and provides extensibility, as its classifier is trained with real sequence data. Finally, DNASCAN leverages N-gram analysis and Bayesian change-point detection to provide excellent sensitivity, flexibility, and efficiency.     

A graphical illustration of this methodology and experimental design is provided in **Figure 1**, where the left and middle panels describe the three primary analytical components, N-gram frequency analysis, supervised random forest classification, and Bayesian change-point detection. This study design consists of two main experiments. The first experiment was a proof of concept and was performed by randomly selecting and spiking-in E. coli. DNA segments at four impurity levels [0.5, 1, 2.5, and 5%] into the entire reference genome of C. elegans. These spiked-in fragment sizes of E. coli DNA ranged from 5kb to 80kb and were inserted into five randomly selected locations along the C. elegans genome. The second experiment used the human reference genome to more accurately gauge the accuracy and resolution of this methodology. Fifth-order N-gram analysis was used for all experiments

### Figure 1. Overview of DNASCAN methodology and experimental design. 
<img src="https://github.com/jmal0403/DNASCAN/blob/main/Figure_01.png" width="100%" height="100%">
[[https://github.com/jmal0403/DNASCAN/blob/master/main/Figure_01.png|alt=Fig.1]]

## Demonstration 1
### C.elegans and E. coli contamination

We will calculate fifth-order N-grams for both species.

### Getting Started

First, to get started, install and load the DNASCAN R library. First, you'll need "devtools", "remotes", and "githubinstall" libraries.

```
# Install and Load "devtools"
install.packages("devtools")
library("devtools")

# Install and Load "remotes"
install.packages("remotes")
library("remotes")

# Install and Load "githubinstall"
install.packages("githubinstall")
library("githubinstall")

# Finally! We can install "DNASCAN"
remotes::install_git("https://github.com/jmal0403/DNASCAN")

# Load package
library(DNASCAN)
```

### Download Reference Genomes from NCBI
Next, we need to download the reference genomes for both species. 
``` 
# Load the genomes of interest
# Caenorhabditis elegans
c.elegans.genome <- DNASCAN::loadRefGenome("Caenorhabditis elegans")
# E. coli
e.coli.genome <- DNASCAN::loadRefGenome("Escherichia coli")
```

### Pull sequence data.frames from entire reference genomes
#### Set N-gram order to 5
```
order=5
width(c.elegans.genome)
width(e.coli.genome)
total.seq.c = 100286401
total.seq.e = 168733 

c.elegans.seq <- getSeqFromGenome("Caenorhabditis elegans", c.elegans.genome, total.seq.c, total.seq.c) 
e.coli.seq <- getSeqFromGenome("Escherichia coli", e.coli.genome, total.seq.e, total.seq.e) 
```

### Calculate N-gram frequency tables and construct test-frequency matrix
``` 
# Calculate N-gram frequency tables 
c.elegans.freq.df <- getFreqDF(c.elegans.seq.df, total.seq.c, seg.len.c, order, "C") 
e.coli.freq.df <- getFreqDF(e.coli.seq.df, total.seq.e, seg.len.e, order, "E") 
# Combine data.frames
final.df = NULL
final.df <-bind_rows(c.elegans.freq.df, e.coli.freq.df)
final.df$class <- as.factor(final.df$class)
# Save it 
save(final.df, file="final.df.RData")
```

### Train model
#### Train the RF with N-gram frequency tables for the entire referene genomes of both species
``` 
rf_model <- randomForest(class ~ ., data = final.df, ntree = 2000, mtry = 222, importance = TRUE)
```
## Experiment 1 - Spike-in E. coli. into C. elegans
#### 5% impurity, 100kb segment size, 50Mb of total sequence, and 500 iterations
```
# 5% purity and 500 iterations
total.seq.c = 50000000		# 50Mb
total.seq.e = 168000 	        # 168k
seg.len.c = 100000		# 100k
seg.len.e = 100000		# 100k

total.purity <- ((5 * seg.len.c * 5) / total.seq.c )* 100
print(paste0("Purity: ", total.purity, "%"))
```
### Pull sequence data.frames from entire reference genomes
```
# First, we must pull the sequence using the defined segement lengths
c.elegans.seq <- getSeqFromGenome("Caenorhabditis elegans", c.elegans.genome, total.seq.c, seg.len.c) 

e.coli.seq <- getSeqFromGenome("Escherichia coli", e.coli.genome, total.seq.e, seg.len.e) 
```

### Spike in and calculate N-gram frequency tables
```
# Spike-in E. coli DNA into C. elegans
c.elegans.seq.mut.df <- runSpikeIn(c.elegans.seq, e.coli.seq, seg.len.c, seg.len.e)

# Calcuate the N-gram frequencies of the mutated sequences
c.elegans.freq.mut.df <- getFreqDF(c.elegans.seq.mut.df, total.seq.c, seg.len.c, order, "M")
```

### Run DNASCAN
```
res.df <- runDNASCAN(c.elegans.freq.mut.df, rf_model)
```

### Calculate and plot change-point analysis
```
# Change-point detection
o = beast(res.df$exp.val, season='none', ncpStat='pct90')
print(o)
plot(o, vars =c('y','s','scp','sorder','t','tcp','slpsgn'), interactive=FALSE, xlab="", cex.lab=1.3)
```
### Figure 2. Demonstration 1: Results
<img src="https://github.com/jmal0403/DNASCAN/blob/main/Figure_02.png" width="100%" height="100%">


## Demonstration 2
### Human genome and E. coli contamination

#### Load the genomes of interest
#### Human and E. coli
```
# human
#human.genome <- loadRefGenome("Homo sapiens")
#save(human.genome, file="human.genome.RData")

# E. coli
e.coli.genome <- loadRefGenome("Escherichia coli")
```

### Pull sequence data.frames from entire reference genomes
#### Set N-gram order to 5
```
order=5
# sum(width(human.genome)) =  3,298,430,636 bp
# sum(width(e.coli.genome)) = 168,733 bp
total.seq.h = 1000000000		# 1B
total.seq.b = 168733 			# 168733

human.seq.df=NULL
e.coli.seq.df=NULL
# Pull sequence from reference genomes 
human.seq.df <- getSeqFromGenome("Homo sapiens", human.genome, total.seq.h, total.seq.h) 
e.coli.seq.df <- getSeqFromGenome("Escherichia coli", e.coli.genome, total.seq.b, total.seq.b) 
```

### Calculate N-gram frequency tables and construct test-frequency matrix
```
# Calculate N-gram frequency tables 
human.freq.df <- getFreqDF(human.seq.df, total.seq.c, total.seq.c, order, "H") 
e.coli.freq.df <- getFreqDF(e.coli.seq.df, total.seq.e, total.seq.e, order, "E") 
```

### Train the RF model
```
# Train model
final.df.2 = NULL
final.df.2 <-bind_rows(human.freq.df, e.coli.freq.df)
final.df.2$class <- as.factor(final.df.2$class)
#save(final.df.2, file="final.df.2.RData")

# Random Forest
rf_model.2 <- randomForest(class ~ ., data = final.df.2, ntree = 2000, mtry = 222, importance = TRUE)
```

### Experiment 2
#### 0.1% purity and 5000 iterations
```
total.seq.h = 50000000			# 50M
total.seq.b = 168733 			# 168733
seg.len.h = 10000				# 50k
seg.len.b = 10000				# 50k

total.purity <- (( 5 * seg.len.b * 5) / total.seq.h ) * 100
print(paste0("Impurity: ", total.purity, "%"))
print(paste0("Iterations: ", total.seq.h/seg.len.h))

human.seq <- getSeqFromGenome("Homo sapiens", human.genome, total.seq.h, seg.len.h) 
e.coli.seq <- getSeqFromGenome("Escherichia coli", e.coli.genome, total.seq.b, seg.len.b) 

#### Calculate N-gram frequency tables 

human.freq.df.og <- getFreqDF(human.seq, total.seq.h, seg.len.h, order, "H") 
human.freq.df <- human.freq.df.og[,1:1360]

#### 200 randomly selected bootraps
no.tests=200
post.prob <- 0.5
for (j in 1:no.tests) {
         human.seq.df=NULL
         est.purity=NULL
         est.break.points=NULL
         # Spike in
         human.seq.mut.df <- runSpikeIn(5, human.seq, e.coli.seq, seg.len.h, seg.len.b)
         # Calculate N-gram frequency tables for MUT seq
         final.mut.df <- modelMutation(spike.in.loc, human.seq.mut.df,  human.freq.df)
         res.df <- runDNASCAN(final.mut.df, rf_model.2)
         total.segs <- as.numeric(table(res.df$prob< post.prob)[2])
         impurity = total.segs * seg.len.b  / total.seq.h * 100
         final.impurity <- c(final.impurity, impurity)
         est.break.points <- res.df[res.df$prob< post.prob,]$x
         rel.bp.error[j] <- ( spike.in.loc- min(est.break.points)-2 )/ spike.in.loc
}
```

### Figure 3. Demonstration 2: Results
<img src="https://github.com/jmal0403/DNASCAN/blob/main/Figure_03.png" width="100%" height="100%">

## Conclusions:
To establish theoretical feasibility, a number of fundamental assumptions and hypotheses have been addressed. Specifically, it has been demonstrated that relatively small training sets of bacterial DNA sequences can be efficiently leveraged to optimize the detection of biological sequence contaminants across a wide range of organisms of varying taxonomic distances, offering flexibility and extensibility to this approach. It is important to note that the E. coli reference genome totals just over 186kb in length. Because N-gram analysis offers a rich variable space by providing a numerical representation of natural sequence structures and complex syntax patterns encoded in DNA, it is ideal for the identification of cross-species DNA artifacts. Further, Bayesian change-point detection complements this probabilistic classification methodology and offers precise and reliable breakpoint detection and accuracy at relatively low contamination rates.
