# SPHK1 in prostate cancer | Figure 4B, 4G and 4H

This repository reproduces the gene overlap in Figure 4B and the GO and KEGG plots in Figure 4G and 4H from the study's archived inputs.

## Run

Download and extract the repository. Open a terminal in the folder containing this README and run both commands. Only a standard R installation is needed (tested with R 4.6.1 on Windows).

~~~sh
Rscript --vanilla scripts/Figure4B.R
Rscript --vanilla scripts/Figure4GH.R
~~~

Alternatively, set the R working directory to the repository root and run both lines.

~~~r
source("scripts/Figure4B.R")
source("scripts/Figure4GH.R")
~~~

Both scripts create **output/** automatically. They write PDF and PNG figures and CSV tables there. Rerunning overwrites generated files. A failed data check stops the corresponding script.

## Input files

| File in data/ | Origin and use |
| --- | --- |
| DEG_2396.csv | Significant genes and associated statistics from the DEG_Genes worksheet |
| FerrDb_2899.csv | Cleaned symbols from the combined FerrDb list used for the Venn diagram |
| Intersection_328.csv | Archived intersection with DEG statistics, used to verify the recalculated overlap |
| SPHK1_11_genes.csv | Human gene symbols and IDs from the Metascape Annotation worksheet |
| Metascape_112.csv | Original Metascape enrichment export from Enrichment_GO/_FINAL_GO.csv |

## Figure 4B

The script verifies that all 2,396 differentially expressed genes (657 upregulated and 1,739 downregulated) satisfy |logFC| > 1 and adj.P.Val < 0.05. Removing 12 category labels from the 2,911 rows of the combined FerrDb list yielded 2,899 gene symbols across multiple regulated cell death categories.

The script trims whitespace and converts gene symbols to uppercase before matching. The two lists share 328 genes (95 upregulated and 233 downregulated). The DEG list contains 2,068 additional genes, and the FerrDb list contains 2,571 additional genes. The script saves a separate CSV file for each region of the Venn diagram.

## Figure 4G and 4H

All 11 candidate genes are among the 328 shared genes. The script verifies the mapped gene identifiers and hit counts for all 112 enrichment terms. According to the Metascape report, the analysis used a genome-wide background and retained terms with P < 0.01, at least three overlapping genes and an enrichment factor > 1.5.

The script ranks terms by increasing P value within each category and plots the top 10 of 52 GO biological processes and the top 10 of 32 KEGG pathways. Bar lengths represent -log10(P), and labels indicate the number of matching genes. All112.csv contains all terms, and Top20.csv contains the 20 plotted terms in display order.
