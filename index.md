# MatriSpace R package

Use `matrispace` to score matrisome gene sets, annotate extracellular
matrix (ECM) niches and examine spatial gene expression in R. For an
interactive analysis, use the [online
app](https://izzilab-matrispace.share.connect.posit.cloud/) or [run the
Shiny app
locally](https://github.com/Theayomideo/matrispace-app#installation).

## Installation

The package requires R 4.1.0 or later. Install `openxlsx` with
`matrispace` to read the niche marker definitions used in the example
below.

``` r

install.packages("pak")
pak::pkg_install(c("Theayomideo/matrispace", "openxlsx"))
```

## Quick start

Start with a Seurat object for one tissue section. Keep the counts in
the active assay if
[`prepare_object()`](https://Theayomideo.github.io/matrispace/reference/prepare_object.md)
needs to run SCTransform. For a SpatialExperiment object, use
[`convert_spe_to_seurat()`](https://Theayomideo.github.io/matrispace/reference/convert_spe_to_seurat.md)
first.

``` r

library(matrispace)

seurat_obj <- readRDS("my_visium_data.rds")
seurat_obj <- prepare_object(seurat_obj)
table(seurat_obj$ecm_niche, useNA = "ifany")
```

[`prepare_object()`](https://Theayomideo.github.io/matrispace/reference/prepare_object.md)
checks for existing scores and niche labels before running the
corresponding steps. The `ecm_niche` column contains a label for each
spot. The continuous UCell scores describe expression of the
interstitial ECM and basement membrane signatures.

## Analysis functions

- [`score_matrisome()`](https://Theayomideo.github.io/matrispace/reference/score_matrisome.md)
  scores matrisome categories and gene sets with UCell.
- [`annotate_ecm_niches()`](https://Theayomideo.github.io/matrispace/reference/annotate_ecm_niches.md)
  assigns spots using ScType marker scores from the SCT assay. Pass a
  marker workbook with `markers_path` to use your own definitions.
- [`score_matrisome_pair_coexpression()`](https://Theayomideo.github.io/matrispace/reference/score_matrisome_pair_coexpression.md)
  measures expression of gene pairs across neighbouring spots.
  [`find_matrisome_pair_enrichment()`](https://Theayomideo.github.io/matrispace/reference/find_matrisome_pair_enrichment.md)
  compares scores between groups.
- [`compute_morans_i()`](https://Theayomideo.github.io/matrispace/reference/compute_morans_i.md)
  measures global spatial autocorrelation and requires `MERINGUE`.
  [`compute_lisa()`](https://Theayomideo.github.io/matrispace/reference/compute_lisa.md)
  measures local spatial association.
- [`plot_spatial_feature()`](https://Theayomideo.github.io/matrispace/reference/plot_spatial_feature.md),
  [`plot_matrisome()`](https://Theayomideo.github.io/matrispace/reference/plot_matrisome.md),
  [`plot_spatial_blend()`](https://Theayomideo.github.io/matrispace/reference/plot_spatial_blend.md)
  and
  [`plot_lisa()`](https://Theayomideo.github.io/matrispace/reference/plot_lisa.md)
  display results on the tissue section.
- [`find_spatially_corrected_ecm_markers()`](https://Theayomideo.github.io/matrispace/reference/find_spatially_corrected_ecm_markers.md)
  uses `spaMM` for within-section comparisons.
  [`find_ecm_de_samples()`](https://Theayomideo.github.io/matrispace/reference/find_ecm_de_samples.md)
  supports sample-level pseudobulk analysis with `DESeq2`.

See [Getting
started](https://Theayomideo.github.io/matrispace/vignettes/getting-started.Rmd)
and the [worked
example](https://Theayomideo.github.io/matrispace/vignettes/matrispace-demo.Rmd).

## Publication

Oshinjo et al. (2026), [MatriSpace – identification and visualization of
spatially resolved ECM gene expression patterns in health and
disease](https://doi.org/10.1242/jcs.264998), *Journal of Cell Science*
139, jcs264998.

[Ayomide Oshinjo](https://orcid.org/0000-0003-4303-0181) 1, [Daiqing
Chen](https://orcid.org/0009-0003-5996-5181) 2, [Petar B.
Petrov](https://orcid.org/0000-0001-5551-8032) 1,3, [Valerio
Izzi](https://orcid.org/0000-0002-9960-4917) 1,3\*, [Alexandra
Naba](https://orcid.org/0000-0002-4796-5614) 2,4\*

1.  Faculty of Biochemistry and Molecular Medicine, University of Oulu,
    Oulu, FI-90014, Finland
2.  Department of Physiology and Biophysics, University of Illinois
    Chicago, Chicago, IL 60612, USA
3.  Infotech Institute, University of Oulu, Oulu, FI-90014, Finland
4.  University of Illinois Cancer Center, Chicago, IL 60612, USA

\* equally-contributing corresponding authors

![MatriSpace graphical
abstract](https://raw.githubusercontent.com/Theayomideo/matrispace-app/main/inst/app/www/graphical_abstract.svg)

MatriSpace graphical abstract

## Acknowledgements

- Authors and maintainers: [Izzi
  Lab](https://www.oulu.fi/en/research-groups/izzi-group) and [Naba Lab
  for ECM Research](https://naba.lab.uic.edu/) (✉️
  <matrisomeproject@gmail.com>)
- This work was supported by the following grants (green: Naba Lab;
  blue: Izzi Lab):

[![Badge](https://img.shields.io/badge/HuBMAP-U01HG012680-lightgreen)](https://commonfund.nih.gov/HuBMAP)
[![Badge](https://img.shields.io/badge/IMAT-R21CA261642-lightgreen)](https://www.cancer.gov/about-nci/organization/cssi/research/imat)
[![Badge](https://img.shields.io/badge/EU-CARES_HORIZON--MSCA--2022--SE--01--01-lightblue)](https://www.cares-eu.org/)
[![Badge](https://img.shields.io/badge/CFF-2023--2024-lightblue)](https://syopasaatio.fi/)
[![Badge](https://img.shields.io/badge/DigiHealth-Oulu_University/Infotech-lightblue)](https://www.oulu.fi/en/research/creating-better-health-our-digital-health-knowhow)
[![Badge](https://img.shields.io/badge/Sigrid_Jus%C3%A9lius-260193-lightblue)](https://sigridjuselius.fi/)

## See also

- [MatriSpace web
  app](https://izzilab-matrispace.share.connect.posit.cloud/)
- [MatriSpace app
  repository](https://github.com/Theayomideo/matrispace-app)
- [The Matrisome
  Project](https://sites.google.com/uic.edu/matrisome/home)
- [MatriCom](https://github.com/Izzilab/MatriCom)

## License

Copyright (c) 2026 MatriSpace authors.

MatriSpace is licensed under the [GNU General Public License version
3](https://Theayomideo.github.io/matrispace/LICENSE). You may use,
modify, and redistribute the software under the terms of this license.
The software is provided without warranty.

Third-party code retains its original copyright and license notices.
