# Metopid_host-symbiont_popgen
Scripts for population genomic analyses performed in the paper: "Single-cell population genomics shows intraspecific host switches in archaeal endosymbionts of marine anaerobic ciliates"

PAPER TITLE: Single-cell population genomics shows intraspecific host switches in archaeal endosymbionts of marine anaerobic ciliates

ABSTRACT: Symbiosis is an ecologically and evolutionary significant strategy for virtually all life on Earth. Eukaryotes inhabiting extreme environments rely on syntrophic symbioses with microbes to establish new niches, such as globally expanding oxygen-depleted habitats. Intracellular methanogenic archaea, facilitating the anaerobic metabolism of their ciliate hosts, may hold the answer to eukaryotic transitions to obligate anaerobiosis. Yet, mechanisms underlying symbiont acquisition, transmission, and host-symbiont specificity remain understudied, especially below species level. Here, we present intraspecific genomic analysis of eleven populations of the archaeal endosymbiont Methanocorpusculum and its ciliate host Metopus from intertidal sediment locations spanning meters to 1000s of kilometers. We assessed symbiont-host co-diversification and genetic variation and revealed possible local symbiont exchange and horizontal transmission at small spatial scales, with distinct dispersal processes and/or environmental pressures affecting each partner. Genomically, both long-term co-cultivated and freshly isolated host and symbiont populations formed location-specific clusters, with ecological factors likely driving genomic and metabolic divergence. These findings unveil the complexity of the intraspecific variation and host-symbiont population structure in anaerobic archaea-eukaryote liaisons, emphasizing the need for integrative genomic and ecological approaches to resolve transmission dynamics and environmental drivers underlying cross-domain microbial interactions.

GENERAL INFORMATION

1. Author Information:

	A. Johana Rotterová
	   Department of Marine Sciences, University of Puerto Rico Mayagüez, Puerto Rico, USA
	   Graduate School of Oceanography, University of Rhode Island, Narragansett, Rhode Island, USA
	   Email: johana.rotterova@upr.edu
	
	B. Corinna Breusing
	   Graduate School of Oceanography, University of Rhode Island, Narragansett, Rhode Island, USA
	   Email: cbreusing@uri.edu
	
	C. Anna Schrecengost
	   Graduate School of Oceanography, University of Rhode Island, Narragansett, Rhode Island, USA
	   Email: aschrecengost@uri.edu

	D. Ivan Čepička
	   Department of Zoology, Faculty of Science, Charles University, Prague, Czech Republic
	   Email: ivan.cepicka@natur.cuni.cz

	E. Roxanne Beinart
	   Graduate School of Oceanography, University of Rhode Island, Narragansett, Rhode Island, USA
	   Email: rbeinart@uri.edu

2. Date range of data collection: 11/2018 - 07/2020

3. Geographic location of data collection: New England (MA, RI, USA) and southern Portugal

4. Funding sources: The work was funded by the Simons Foundation Early Career Investigator in Marine Microbial Ecology and Evolution award, NSF BRC-BIO grant number 2437500, and Czech Science Foundation project no. 23-06004S.

5. DOI for data and code repository: doi:10.5281/zenodo.24606883

CODE & DATA OVERVIEW

CODE

Host_Tree.R: R file containing code to visualize host phylogenetic tree into a pdf file using entry files Astral-Pro3.tre and symbiont tree_metadata.txt; see Figure 1 in publication

Symbiont_Tree.R: R file containing code to visualize symbiont phylogenetic tree into a pdf file using entry files RAxML_bipartitions.core_genes.tre and host tree_metadata.txt; see Figure 1 in publication

Host_PCA.r: R file containing code to run principal component analysis plot of host genetic variants using entry files F25B-A1A10.covMat, F25B-A1A10.ibsMat, and F25B-A1A10.txt; see Figure 2 in publication

Symbiont_PCoA.R: R file containing code to run principal component analysis plot of symbiont genetic variants using entry files Methanocorpusculum.clst, Methanocorpusculum.Freebayes.FINAL.CT.FORMAT, and Methanocorpusculum.Freebayes.FINAL.GT.FORMAT; see Figure 2 in publication

KEGG_PCoA.R: R file containing code to run principal component analysis plot of KEGG module completeness in symbiont populations using entry files kegg-metabolism-enzyme_hits-MATRIX_modified.txt, 
kegg-metabolism-module_pathwise_completeness-MATRIX_modified.txt, kegg-metabolism-module_stepwise_completeness-MATRIX_modified.txt, and metadata.txt; see Figure 3 in publication

DotPlot.r: R file containing code to visualize significantly enriched KOfam terms in symbiont strains using entry file Functional_enrichment.txt as a functional enrichment categories dotplot; see Figure 4 in publication

StrainHeatmap.r: R file containing code to create heatmap of relative symbiont strain proportions across hosts using entry files StrainFrequencies.txt and sample_metadata.txt; see Figure S4 in Supplemental Materials of publication

MantelTest.r: R file containing code to perform congruence testing using entry files Host_patristic_distance.txt and Symbiont_patristic_distance.txt; see Results of publication

DATA

Folder Fig1
RAxML_bipartitions.core_genes.tre: symbiont phylogenomic tree file based on 1,225 core gene sequences of the symbionts constructed with RAxML
symbiont_tree_metadata.txt: text file containing symbiont tree metadata 
Astral-Pro3.tre: phylogenetic tree file based on consensus multi-gene mitochondrial phylogeny of host ciliates constructed with ASTRAL-Pro
host_tree_metadata.txt: text file containing host tree metadata

Folder Fig2
F25B-A1A10.covMat: R text file containing host pairwise genetic covariance matrix
F25B-A1A10.ibsMat: R text file containing matrix of pairwise identity-by-state (IBS) proportions
F25B-A1A10.txt: text file containing metadata for host PCA analysis
Methanocorpusculum.clst: cluster file containing symbiont metadata for PCA analysis
Methanocorpusculum.Freebayes.FINAL.CT.FORMAT: file containing symbiont metadata for PCA analysis
Methanocorpusculum.Freebayes.FINAL.GT.FORMAT: genotype file containing symbiont metadata for PCA analysis

Folder Fig 3
kegg-metabolism-enzyme_hits-MATRIX_modified.txt: matrix file generated by anvi’o 
kegg-metabolism-module_pathwise_completeness-MATRIX_modified.txt: text file containing presence absence enzyme matrix
kegg-metabolism-module_stepwise_completeness-MATRIX_modified.txt: text file containing presence absence enzyme matrix
metadata.txt: text file containing metadata for principal component analysis plot of KEGG module completeness

Folder Fig4
Functional_enrichment.txt: text file containing metadata for dotplot of significantly enriched KOfam terms

Folder FigS4
sample_metadata.txt: text file containing sample metadata for heatmap of relative symbiont strain proportions
StrainFrequencies.txt: text file containing strain frequencies

Folder Mantel_test
Host_patristic_distance.txt: text file containing host patristic distances
Symbiont_patristic_distance.txt: text file containing symbiont patristic distances

2. Relationship between files, if important: 
Data and metadata files were used in R code files as outlined in description of each code file.

SOFTWARE

Packages used in R:

	adegenet (data manipulation, multivariate analysis)
	ade4 (multivariate statistics)
	ape (data visualization)
	circlize (data visualization)
	ComplexHeatmap (data visualization)
	dplyr (data manipulation)
	forcats (data manipulation)
	geosphere (spatial analysis)
	ggplot2 (data visualization)
	ggtree (data visualization and annotation)
	ggrepel (data visualization)
	gridExtra (data visualization)
	MetBrewer (data visualization)
	ncf (spatial analysis)
	poppr (genetic analysis)
	pegas (data manipulation, variance analysis)
	phangorn (data visualization)
	RColorBrewer (data visualization)
	tidyr (data manipulation)
	tidyverse (data manipulation)
	vegan (multivariate statistics)
	
