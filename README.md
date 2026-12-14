# Analysis of African _T. pallidum_ genomes (including from the MAGUS study)


Raw & intermediate data, code, and analysis underlying analysis of _T. pallidum_ subspecies _pallidum_ genome dynamics from Africa, contextualised using global genomes. Includes a complete RNotebook including primary analysis and figure generation. 
 
## Code testing
To use this code, first clone the repo
```
git clone https://github.com/matbeale/MAGUS_analysis
```


Then open the RNotebook (`MAGUS_Tp_Genome_analysis_07-2026.nb.rmd`) using Rstudio.
\
<br />

The Rnotebook contains internal paths for the repo, and should find all data. In some cases, lengthy steps are set to ```eval=F``` or commented out, with the intermediate results files available to continue running the code (although those steps can still be run).


## Package list

| Package | Version |
|---|---|
| ape | 5.8.1 |
| broom | 1.0.13 |
| circlize | 0.4.16 |
| cowplot | 1.2.0 |
| devtools | 2.4.5 |
| furrr | 0.4.0 |
| ggbeeswarm | 0.7.3 |
| ggeffects | 2.3.2 |
| ggforce | 0.5.0 |
| ggh4x | 0.3.0 |
| ggnetwork | 0.5.14 |
| ggnewscale | 0.5.2 |
| ggrepel | 0.9.8 |
| ggridges | 0.5.7 |
| ggsankey | 0.0.99999 |
| ggstance | 0.3.7 |
| ggtree | 4.0.4 |
| ggupset | 0.4.1 |
| ggvenn | 0.1.19 |
| igraph | 2.3.3 |
| iNEXT | 3.0.2 |
| intergraph | 2.0.4 |
| lme4 | 2.0.6 |
| lubridate | 1.9.5 |
| mapdata | 2.3.1 |
| maps | 3.4.2.1 |
| network | 1.19.0 |
| phytools | 2.4.4 |
| Polychrome | 1.5.4 |
| RColorBrewer | 1.1.3 |
| readxl | 1.4.5 |
| rPinecone | 0.1.0 |
| scatterpie | 0.2.4 |
| sf | 1.0.20 |
| tidytree | 0.4.8 |
| tidyverse | 2.0.0 |
| treeio | 1.34.0 |
| treespace | 1.1.4.3 |
