# Licences and third-party material

This file covers both parts of the release: the code and small tables on GitHub, and the data package on Zenodo.

## What the authors release
| Material | Terms |
|---|---|
| Code written by the authors | MIT (`LICENSE` in the code repository) |
| Data and tables produced by the authors | CC BY 4.0: free to reuse with citation of the paper |
| Figure images (`SCR_insects_paper/7_figures/static/`, `SCR_figures_RStudio/static/`) | The authors' own figures, included only as a reference for the page layout. No reuse licence is given; neither MIT nor CC BY 4.0 applies |
| Figure layout files in the data package (legends, icons, reference positions; `source/config/figure*_layout/`, `source/config/suppl_wetlab/s27_s28_confidence.tsv`) | The same: included only to rebuild the page layout; no reuse licence is given |

## What comes from other sources
This material keeps the terms of its source. Please cite the source when you reuse it. Raw sequencing reads are not
redistributed.

| Material | Source | Terms stated by the source |
|---|---|---|
| Published readthrough gene sets (`three_sourses_annotation_3UTR_extension.csv`) | Jungreis et al. 2011, doi 10.1101/gr.119974.110; Dunn et al. 2013, doi 10.7554/eLife.01179; Jungreis et al. 2016, doi 10.1093/molbev/msw189 | 2013 and 2016: CC BY. 2011: free to read, no Creative Commons licence found; gene identifiers and coordinates are used here with citation |
| Conserved readthrough genes and transcript tables (`*_Jungreis2016.tsv`) | Jungreis et al. 2016, doi 10.1093/molbev/msw189 | CC BY |
| Gene and transcript tables, annotation files (`flybase_r5.57_*`, `*.gtf`), modified by the authors | FlyBase release 5.57 | CC BY 4.0 (https://wiki.flybase.org/wiki/FlyBase:About) |
| Choice of one transcript per gene in the annotation files | guided by APPRIS (https://appris.bioinfo.cnio.es) | CC BY-NC-ND 4.0 (https://github.com/appris/appris/blob/master/LICENSE.md). The APPRIS table is not redistributed; the download address is in `SCR_insects_paper/0_upstream_processing/annotation/README.md` |
| Gene symbols (`screen_gene_symbols.tsv`, `gene_symbols_org.Dm.eg.db_3.21.0.tsv`) | Bioconductor package org.Dm.eg.db 3.21.0; FlyBase release 5.57 | see the package page; FlyBase as above |
| Conservation tables (`info_about_positions_*`), RNAz results | computed by the authors from UCSC multiple alignments | https://www.genome.ucsc.edu/conditions.html |
| Test alignment and chain (`SCR_insects_paper/0_upstream_processing/test_data/*.gz`) | small pieces of UCSC multiz27way (dm6, chromosome 4) and dm3ToDm6 | https://www.genome.ucsc.edu/conditions.html |
| PhyloCSF table (`PhyloCSF3Frames.dmel5.57.dm3.tsv`) | PhyloCSF tracks for the fly genome | included with permission |
| Localisation predictions (`deeploc_main_*.csv`) | computed by the authors with DeepLoc 2 (DTU Health Tech) | server free for all users; please cite DeepLoc |
| Disorder predictions (`AiUPred_summary.tsv`) | computed by the authors with AIUPred | please cite AIUPred |
| Counts and profiles from public Ribo-seq and RNA-seq | studies listed in Supplementary Table T1 | derived data; please cite the original studies |
| Proteomics results | the authors' search of public mass-spectrometry data (Supplementary Table T8) | derived data; please cite the original studies |
| Plasmid maps (Supplementary Figures S14, S15) | drawn with SnapGene software (from Dotmatics; available at snapgene.com) | see figure images above |
