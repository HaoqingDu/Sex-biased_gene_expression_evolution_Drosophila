# Sex-biased gene expression evolution in Drosophila

Latest update 2026/12/10

This is the repository for data and scripts in the manuscript "A phylogenetic perspective on the sex-biased evolution of gene expression in Drosophila" (doi: ).

### Directory structure

```

├── README.md          # Project documentation
├── data/
│   ├── Drosophila Heads and Bodies Expression/HeadsBodies_1to1_TPM.csv      # raw TPM matrix table from Glaser-Schmitt & Parsch 2026
    ├── expression_TPM/
        └── ...             # Nexus files 
    ├── phylogeny/Drosophila_rooted_codon_strict_MAP.tre        # tre file of our time-calibrated phylogeny
|   └── Orth.txt            # list of orthologues (written as OMA group numbers from Drosophila Heads and Bodies Expression/HeadsBodies_1to1_TPM.csv)
├── scripts/
│   ├── R
        ├── parsing_rawdata.R            # to transfer raw TPM matrix into .nex files for each orth, each sex and body part
        ├── summary_OU_shared_opt.R            # to summarize log files of the OU model with a shared optimum across species, and generate tables for parameters 
        ├── summary_OU_branchshift.R            # to summarize log files of the branch-specific OU model, and generate tables for each sex and body part
        └── summary_bias.R            # to summarize the sex-biased expression optima on each branch based on the results of the branch-specific OU model
│   └── Rev
        ├── time_tree_reconstruction/.        # Rev scripts for time-calibrated phylogeny reconstruction
        ├── OU_shared_opt.Rev            # Rev script for the OU model with a shared optimum      
        └── OU_branchshift.Rev            # Rev script for the branch specific OU model
```


### Softwares

RevBayes v1.3.2 https://github.com/revbayes/revbayes

R v4.3.1
