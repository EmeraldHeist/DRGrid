# Credits and how to cite

## Citing DRGrid

See [`CITATION.cff`](../CITATION.cff) (GitHub's "Cite this repository" button uses it).

## The example dataset

The worked example uses a public experiment. If you use the example or its data, cite the paper and the data deposit:

- Villeneuve DL, Blackwell BR, Bush K, Harrill J, Harris F, Hazemi M, Le M, Stacy E, Flynn KM. Transcriptomics-based points of departure for *Daphnia magna* exposed to 18 per- and polyfluoroalkyl substances. *Environmental Toxicology and Chemistry* 2025;44(9):2470-2484. doi:[10.1002/etc.5838](https://doi.org/10.1002/etc.5838). PubMed 38450772.
- Data: Gene Expression Omnibus series [GSE245268](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245268); raw reads under BioProject PRJNA1018977. DRGrid does not redistribute these data (see [the example](../examples/villeneuve_pfas/README.md) for how to download them).

The authors are not affiliated with DRGrid and have not endorsed it or reviewed the example analysis.

## Software DRGrid builds on

DRGrid stands on the following software. The citation text below comes from each package's own `citation()` record as installed when this file was written; please cite the ones you rely on. Bibliographic entries are in [`references.bib`](references.bib).

| Software | Used for | Version when written |
|---|---|---|
| R | the language and environment DRGrid runs in | 4.4.2 |
| limma | linear models and moderated statistics for the dose tests | 3.62.2 |
| edgeR | TMM normalisation, low-count filtering and CPM | 4.4.2 |
| DESeq2 | variance-stabilising transform and size factors | 1.46.0 |
| GSVA | per-library gene-set scores | 2.0.7 |
| data.table | fast tables | 1.18.2.1 |
| yaml | reading configuration files | 2.3.12 |
| ggplot2 | figures | 4.0.2 |
| patchwork | combining figures | 1.3.2 |
| rmarkdown | the HTML report | 2.30 |
| knitr | the HTML report | 1.51 |
| jsonlite | run provenance files | 2.0.0 |
| testthat | the test suite | 3.3.2 |
| ComplexHeatmap | optional: step and gradient heatmaps | 2.22.0 |
| variancePartition | optional: variance partition | 1.36.3 |
| lme4 | optional: mixed models for variance partition | 2.0.1 |
| fgsea | optional: preranked gene-set test | 1.32.4 |
| globaltest | optional: Goeman global test | 5.60.0 |
| sva | optional: hidden-batch check | 3.54.0 |

pandoc (https://pandoc.org) converts the report to HTML; it has no formal citation.

## Citation text

### R

> R Core Team (2024). _R: A Language and Environment for Statistical
> Computing_. R Foundation for Statistical Computing, Vienna, Austria.
> <https://www.R-project.org/>.

### limma

> Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK (2015).
> “limma powers differential expression analyses for RNA-sequencing and
> microarray studies.” _Nucleic Acids Research_, *43*(7), e47.
> doi:10.1093/nar/gkv007 <https://doi.org/10.1093/nar/gkv007>.

### edgeR

> Chen Y, Chen L, Lun ATL, Baldoni P, Smyth GK (2025). “edgeR v4:
> powerful differential analysis of sequencing data with expanded
> functionality and improved support for small counts and larger
> datasets.” _Nucleic Acids Research_, *53*(2), gkaf018.
> doi:10.1093/nar/gkaf018 <https://doi.org/10.1093/nar/gkaf018>.

### DESeq2

> Love MI, Huber W, Anders S (2014). “Moderated estimation of fold change
> and dispersion for RNA-seq data with DESeq2.” _Genome Biology_, *15*,
> 550. doi:10.1186/s13059-014-0550-8
> <https://doi.org/10.1186/s13059-014-0550-8>.

### GSVA

> Hänzelmann S, Castelo R, Guinney J (2013). “GSVA: gene set variation
> analysis for microarray and RNA-Seq data.” _BMC Bioinformatics_, *14*,
> 7. doi:10.1186/1471-2105-14-7 <https://doi.org/10.1186/1471-2105-14-7>,
> <https://doi.org/10.1186/1471-2105-14-7>.

### data.table

> Barrett T, Dowle M, Srinivasan A, Gorecki J, Chirico M, Hocking T,
> Schwendinger B, Krylov I (2026). _data.table: Extension of
> `data.frame`_. R package version 1.18.2.1,
> <https://CRAN.R-project.org/package=data.table>.

### yaml

> Stephens J, Simonov K (2025). _yaml: Methods to Convert R Data to YAML
> and Back_. R package version 2.3.12,
> <https://CRAN.R-project.org/package=yaml>.

### ggplot2

> Wickham H (2016). _ggplot2: Elegant Graphics for Data Analysis_.
> Springer-Verlag New York. ISBN 978-3-319-24277-4,
> <https://ggplot2.tidyverse.org>.

### patchwork

> Pedersen T (2025). _patchwork: The Composer of Plots_. R package
> version 1.3.2, <https://CRAN.R-project.org/package=patchwork>.

### rmarkdown

> Allaire J, Xie Y, Dervieux C, McPherson J, Luraschi J, Ushey K, Atkins
> A, Wickham H, Cheng J, Chang W, Iannone R (2025). _rmarkdown: Dynamic
> Documents for R_. R package version 2.30,
> <https://github.com/rstudio/rmarkdown>.
> 
> > Xie Y, Allaire J, Grolemund G (2018). _R Markdown: The Definitive
> Guide_. Chapman and Hall/CRC, Boca Raton, Florida. ISBN 9781138359338,
> <https://bookdown.org/yihui/rmarkdown>.
> 
> > Xie Y, Dervieux C, Riederer E (2020). _R Markdown Cookbook_. Chapman
> and Hall/CRC, Boca Raton, Florida. ISBN 9780367563837,
> <https://bookdown.org/yihui/rmarkdown-cookbook>.

### knitr

> Xie Y (2025). _knitr: A General-Purpose Package for Dynamic Report
> Generation in R_. R package version 1.51, <https://yihui.org/knitr/>.
> 
> > Xie Y (2015). _Dynamic Documents with R and knitr_, 2nd edition.
> Chapman and Hall/CRC, Boca Raton, Florida. ISBN 978-1498716963,
> <https://yihui.org/knitr/>.
> 
> > Xie Y (2014). “knitr: A Comprehensive Tool for Reproducible Research in
> R.” In Stodden V, Leisch F, Peng RD (eds.), _Implementing Reproducible
> Computational Research_. Chapman and Hall/CRC. ISBN 978-1466561595.

### jsonlite

> Ooms J (2014). “The jsonlite Package: A Practical and Consistent
> Mapping Between JSON Data and R Objects.” _arXiv:1403.2805 [stat.CO]_.
> <https://arxiv.org/abs/1403.2805>.

### testthat

> Wickham H (2011). “testthat: Get Started with Testing.” _The R
> Journal_, *3*, 5-10.
> <https://journal.r-project.org/articles/RJ-2011-002/>.

### ComplexHeatmap

> Gu Z, Eils R, Schlesner M (2016). “Complex heatmaps reveal patterns and
> correlations in multidimensional genomic data.” _Bioinformatics_.
> doi:10.1093/bioinformatics/btw313
> <https://doi.org/10.1093/bioinformatics/btw313>.
> 
> > Gu Z (2022). “Complex Heatmap Visualization.” _iMeta_.
> doi:10.1002/imt2.43 <https://doi.org/10.1002/imt2.43>.

### variancePartition

> Hoffman GE, al. e (2023). “Efficient differential expression analysis
> of large-scale single cell transcriptomics data using dreamlet.”
> _bioRxiv_. doi:10.1101/2023.03.17.533005
> <https://doi.org/10.1101/2023.03.17.533005>.
> 
> > Hoffman GE, Roussos P (2020). “dream: Powerful differential expression
> analysis for repeated measures designs.” _Bioinformatics_.
> doi:10.1093/bioinformatics/btaa687
> <https://doi.org/10.1093/bioinformatics/btaa687>.
> 
> > Hoffman GE, Schadt EE (2016). “variancePartition: Interpreting drivers
> of variation in complex gene expression studies.” _BMC Bioinformatics_,
> *17*. doi:10.1186/s12859-016-1323-z
> <https://doi.org/10.1186/s12859-016-1323-z>.

### lme4

> Bates D, Mächler M, Bolker B, Walker S (2015). “Fitting Linear
> Mixed-Effects Models Using lme4.” _Journal of Statistical Software_,
> *67*(1), 1-48. doi:10.18637/jss.v067.i01
> <https://doi.org/10.18637/jss.v067.i01>.

### fgsea

> Korotkevich G, Sukhov V, Sergushichev A (2019). “Fast gene set
> enrichment analysis.” _bioRxiv_. doi:10.1101/060012
> <https://doi.org/10.1101/060012>,
> <http://biorxiv.org/content/early/2016/06/20/060012>.

### globaltest

> Goeman JJ, Oosting J (2023). _Globaltest: testing association of a
> group of genes with a clinical variable_. R package version 5.60.0.
> 
> > Goeman JJ, van de Geer SA, van Houwelingen JC (2006). “Testing against
> a high-dimensional alternative.” _Journal of the Royal Statistical
> Society, Series B_, 477-493.
> 
> > Goeman JJ, van de Geer SA, de Kort F, van Houwelingen JC (2004). “A
> global test for groups of genes: testing association with a clinical
> outcome.” _Bioinformatics_, 93-99.

### sva

> Leek JT, Johnson WE, Parker HS, Fertig EJ, Jaffe AE, Zhang Y, Storey
> JD, Torres LC (2024). _sva: Surrogate Variable Analysis_.
> doi:10.18129/B9.bioc.sva <https://doi.org/10.18129/B9.bioc.sva>, R
> package version 3.54.0, <https://bioconductor.org/packages/sva>.

## Statistical methods

The statistical methods DRGrid implements (Benjamini-Hochberg false-discovery control, permutation p-values that are never zero, exact binomial intervals, sequential Monte Carlo stopping, the Frisch-Waugh-Lovell projection) are described with their original references in [METHODS.md](METHODS.md). Those references are given from memory there and should be checked before you cite them.
