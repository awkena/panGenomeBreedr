# panGenomeBreedr

`panGenomeBreedr` (`panGB`) is conceptualized to be a unified, crop
agnostic platform for pangenome-enabled breeding that follows
standardized conventions for natural or causal variant analysis using
pangenomes, marker design, and marker QC hypothesis testing (Figure 1).
It seeks to simplify and enhance the use of pangenome resources in
cultivar development.

![panGenomeBreedr workflow: discover variants, select PCILs, design KASP
markers, validate markers and support breeding
decisions](reference/figures/workflow.png)

*Fig. 1.* Conceptual workflow of the panGenomeBreedr (panGB) package for
pangenome-enabled marker development and breeding decisions.

panGB provides customizable R functions for all five steps of the
workflow (Fig. 1):

1.  **Discover variants.** Query a Parquet database of snpEff-annotated
    variants for a candidate gene or region, and filter by predicted
    impact and allele frequency, to find putative causal variants
    (PCVs).
2.  **Select PCILs.** Pick pangenome-characterised introgression lines
    (PCILs) carrying a donor introgression over the target variant, plus
    the most similar lines without it, as test pairs.
3.  **Design KASP markers** for the prioritised variants against the
    reference genome.
4.  **Validate markers** on KASP plate data: check call rates and
    genotype clusters, and test whether controls of known genotype, such
    as PCIL pairs, are called as expected.
5.  **Support breeding decisions** on progeny genotypes: foreground
    selection, trait introgression testing and background recovery
    (RPP).

Marker design, validation and decision support work for any crop.
Variant discovery and PCIL selection currently use a curated sorghum
database, but the functions are generic, so a database for any crop in
the same Parquet schema can be used.

To expand accessibility, `panGB` includes a user-friendly Shiny
application, allowing non-R users to leverage its core features without
requiring R programming experience.

The SNP Viewer tool by LGC Genomics is limited to Windows platforms and
lacks standardized conventions for visualizing positive controls in
marker validation, making it difficult for users to conclusively assess
marker performance. In contrast, `panGB` offers platform-independent
tools for hypothesis testing, quality control (QC), and validation of
KASP markers, addressing a key gap in existing visualization and
validation workflows.

Submit bug reports and feature suggestions, or track changes on the
[issues page](https://github.com/awkena/panGenomeBreedr/issues).

# Requirements

To use this package locally on a machine, the following R packages are
required:

- [ggplot2](https://CRAN.R-project.org/package=ggplot2)

- [gridExtra](https://CRAN.R-project.org/package=gridExtra)

- [reshape2](https://CRAN.R-project.org/package=reshape2)

- [BSgenome](https://bioconductor.org/packages/release/bioc/html/BSgenome.html)

- [Biostrings](https://bioconductor.org/packages/release/bioc/html/Biostrings.html)

- [GenomicRanges](https://bioconductor.org/packages/release/bioc/html/GenomicRanges.html)

- [IRanges](https://bioconductor.org/packages/release/bioc/html/IRanges.html)

- [msa](https://bioconductor.org/packages/release/bioc/html/msa.html)

# Recommended packages

- [Rtools](https://cran.r-project.org/bin/windows/Rtools/rtools43/rtools.html):
  Needed for package development and installation from GitHub on Windows
  PCs.

- [UpSetR](https://CRAN.R-project.org/package=UpSetR): Required for
  generating UpSet plots.

## Installation

First, ensure all existing packages are up to date.

You can install the development version of `panGenomeBreedr` from
[GitHub](https://github.com/awkena/panGenomeBreedr) with:

\
`# Install panGenomeBreedr`\
`if`` ``(``!`[`require`](https://rdrr.io/r/base/library.html)`(`[`"devtools"`](https://devtools.r-lib.org/)`)``)`` `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"devtools"``)`\
\
`devtools``::`[`install_github`](https://devtools.r-lib.org/reference/install-deprecated.html)`(``"awkena/panGenomeBreedr"``)`

### Installing Bioconductor dependency packages

`panGB` depends on a list of Bioconductor packages that may not be
installed automatically alongside `panGB`. To manually install these
packages, use the code snippet below:

\
`# Install and load required Bioconductor packages if not already installed`\
`if`` ``(``!`[`require`](https://rdrr.io/r/base/library.html)`(`[`"BiocManager"`](https://bioconductor.github.io/BiocManager/)`, quietly ``=`` ``TRUE``)``)`` `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BiocManager"``)`\
\
`# Define required Bioconductor packages`\
`bioc_packages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"rtracklayer"``, ``"Rsamtools"``, ``"msa"``, ``"IRanges"``,`\
`                   ``"GenomicRanges"``, ``"BSgenome"``, ``"Biostrings"``, ``"GenomeInfoDb"``)`\
\
`# Install any missing Bioconductor packages`\
`for`` ``(``pkg`` ``in`` ``bioc_packages``)`` ``{`\
\
`  ``if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``pkg``, quietly ``=`` ``TRUE``)``)`` ``{`\
\
`    ``BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(``pkg``, ask ``=`` ``FALSE``, update ``=`` ``FALSE``)`\
\
`  ``}`\
`}`

### Launching the Interactive Web Application

Fulfilling its goal to expand accessibility, `panGenomeBreedr` provides
an interactive web application for code-free analysis. This graphical
interface is perfect for users who prefer not to write R code, offering
point-and-click access to the package’s core features.

To launch the app, simply run the following command in your R console:

\
`# Launch the interactive Shiny application`\
`panGenomeBreedr``::`[`run_app`](https://awkena.github.io/panGenomeBreedr/reference/run_app.md)`(``)`

This will open the panGB application in your default web browser.

# Current Functionality of `panGB`

`panGB` currently provides functionality for the following key tasks:

1.  **Variant discovery**\
    Identify variants within candidate genes or any user-defined genomic
    interval using *snpEff*-annotated VCF files.

2.  **KASP marker design**\
    Generate allele-specific markers targeting either causal variants or
    any variant of interest.

3.  **Marker validation and QC visualization**\
    Produce quality control plots and perform hypothesis-driven
    evaluations to assess marker reliability.

4.  **Decision-support for trait introgression**\
    Guide marker-assisted backcrossing by profiling foreground,
    background, and precision-introgression markers to support selection
    decisions.

👉 For a full tutorial and worked example, check out the
[panGenomeBreedr Workflow
vignette](https://awkena.github.io/panGenomeBreedr/articles/panGenomeBreedr_Workflows.html).

## Troubleshooting

If the package does not run as expected, check the following:

- Was the package properly installed?

- Do you have the required dependencies installed?

- Were any warnings or error messages returned during package
  installation?

- Are all packages up to date before installing panGB?

# Authors and contributors

- [Alexander Wireko Kena](https://github.com/awkena)

- [Israel Tawiah Tetteh](https://github.com/Israel-Tetteh)

- [Clara Cruet
  Burgos](https://www.morrislab.org/people/clara-cruet-burgos)

- [Gaia
  Cortinovis](https://scholar.google.com/citations?user=A0P8PugAAAAJ&hl=en)

- [Fanna Maina](https://www.morrislab.org/people/fanna-maina)

- [Jacques Martin
  Faye](https://sites.google.com/site/morrislaboratory/people/jacques-faye)

- [Linly Banda](https://www.biofortificationlab.org/people/linly-banda)

- [Terry
  Felderhoff](https://www.agronomy.k-state.edu/about/people/faculty/felderhoff-terry/)

- [Geoffrey Preston
  Morris](https://www.morrislab.org/people/geoff-morris)

# License

[GNU GPLv3](https://choosealicense.com/licenses/gpl-3.0/)

# Support and Feedback

For support and submission of feedback, email the maintainer **Alexander
Kena, PhD** at <alex.kena24@gmail.com>
