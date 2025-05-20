---
title: "DNA Sequence Contamination ANalyzer (DNASCAN)"
author: "John Stephen Malamon, PhD"
date: "May 16, 2025"
output: rmarkdown::html_vignette
# vignette: >
#   %\VignetteIndexEntry{DNASCAN}
#   %\VignetteEngine{knitr::rmarkdown}
#   %\VignetteEncoding{UTF-8}
---

```{r, include = FALSE}
knitr::opts_chunk$set(
  eval = FALSE,
  collapse = TRUE,
  comment = "#>"
)
```

## Introduction:

Previously, I introduced DNAnamer, a generalized N-gram frequency analysis framework for the supervised classification of DNA sequences. Please see the following link for more information: https://github.com/jmal0403/DNAnamer.
</br>
</br>
**To cite DNAnamer, please use:** 

<font size="2.25">*Malamon JS. DNA N-gram analysis framework (DNAnamer): A generalized N-gram frequency analysis framework for the supervised classification of DNA sequences. Heliyon. 2024 Aug 24;10(17):e36914. doi: 10.1016/j.heliyon.2024.e36914. PMID: 39281454; PMCID: PMC11399624.*
</font>
</br>
</br>
In summary, DNASCAN is a fast and efficient algorithm designed for detecting biological contaminants within source DNA sequence. For consistency, reference (REF) will be used to refer to source DNA and mutant (MUT) will be used to refer to contaminated DNA. DNASCAN works off of minimal information (sequence only)  and provides extensibility, as its classifier is trained with real sequence data. Finally, DNASCAN leverages N-gram analysis and Bayesian change-point detection to provide excellent sensitivity, flexibility, and efficiency.       

## Overview:

A graphical illustration of this methodology and experimental design was provided in **Figure 1**, where the left and middle panels describe the three primary analytical components, N-gram frequency analysis, supervised random forest classification, and Bayesian change-point detection. This study design consists of two main experiments. The first experiment was a proof of concept and was performed by randomly selecting and spiking-in E. coli. DNA segments at four impurity levels [0.5, 1, 2.5, and 5%] into the entire reference genome of C. elegans. These spiked-in fragment sizes of E. coli DNA ranged from 5kb to 80kb and were inserted into five randomly selected locations along the C. elegans genome. The second experiment used the human reference genome to more accurately gauge the accuracy and resolution of this methodology. Fifth-order N-gram analysis was used for all experiments
<br>
<br>
![Figure 1.Graphical illustration of the DNASCAN methodolgy and experimental design](/Users/malamonj/Desktop/DNASCAN/FIGURES/Figure_01.png){ width=100% }
</br>
</br>
I previously introduced DNAnamer, a novel stochastic modeling and N-gram frequency analysis framework designed for the supervised classification and identification of cross-species DNA sequences. Because DNAnamer was able to accurately (>99%) and reliably identify species-specific DNA segments as small as 40kb in length, I hypothesized that this framework would be ideal for developing an efficient and sensitive analysis toolkit for identifying biological DNA contaminants.The sources and downstream effects of biological DNA contamination are widespread and well-documented, presenting a host of challenges in the analysis of human and non-human DNA sequences. Bacterial contaminants have been noted to significantly affect a variety of human DNA studies, resulting in the miscalling of population variants and genotypes, false estimations of genetic variability, and the detection of thousands of spurious protein structures

## Demonstration 1 - C.elegans and E. coli contamination

We will calculate fifth-order N-grams to classify unknown DNA sequence fragments 100kb in length from two species (human and bat). 

### Getting Started

To get started, install and load the DNASCAN R library. First, you'll need "devtools", "remotes", and "githubinstall" libraries.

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
#remotes::install_git("https://github.com/jmal0403/DNASCAN")
# DNA Sequence Contamination Analysis 
source("/Users/malamonj/DNA N-gram Classifier/CODE/N-gram_SEQ_CLASSIFIER_LIB.R")

```

### Download Reference Genomes from NCBI
Next, we need to download the reference genomes for both species. 
``` 
# Load the genomes of interest
# Caenorhabditis elegans
c.elegans.genome <- loadRefGenome("Caenorhabditis elegans")
# E. coli
e.coli.genome <- loadRefGenome("Escherichia coli")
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
total.seq.e = 168000 	    # 168k
seg.len.c = 100000			# 100k
seg.len.e = 100000			# 100k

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
# Spike in E. coli DNA into C. elegans
c.elegans.seq.mut.df <- runSpikeIn(c.elegans.seq, e.coli.seq, seg.len.c, seg.len.e)

# Calcuate the N-gram frequencies of the mutated sequences
c.elegans.freq.mut.df <- getFreqDF(c.elegans.seq.mut.df, total.seq.c, seg.len.c, order, "M")
```

### Run DNASCAN
```
# Run DNASCAN 
res.df <- runDNASCAN(c.elegans.freq.mut.df, rf_model)
```

### Calculate and plot change-point analysis
```
# Change-point detection
o = beast(res.df$exp.val, season='none', ncpStat='pct90')
print(o)
plot(o, vars =c('y','s','scp','sorder','t','tcp','slpsgn'), interactive=FALSE, xlab="", cex.lab=1.3)
```



