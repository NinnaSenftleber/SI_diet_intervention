# SI_diet_intervention
R code used for management and analyses of data for the paper "Dietary effect on glucose homeostasis is modulated by a loss-of-function variant in the sucrase-isomaltase gene: a randomized, dietary cross-over intervention in Inuit."

There are 3 R scripts for handling and analysing data from continuous glucose monitors (CGM), which are ordered:

- CGM_1_importing_data.R (import of data from each subject and merging into 1 dataset incl. other participant information)
- CGM_2_estimate_gluvar_stats.R (calculating glucose variability measures, statistical analysis of data, making figures)
- CGM_2b_table.R (table of glucose variability measures)

There is 1 R markdown script for handling and analysing data from laboratory analysis of blood samples (lipids and more), including table and figures:

- LAB_stats_tables_figures.Rmd
