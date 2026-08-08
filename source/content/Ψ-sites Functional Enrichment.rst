Ψ-sites Functional Enrichment
===========================================

.. contents::
    :local:

psiFinder ``Ψ-sites Functional Enrichment`` utilize `gprofiler2 <https://cran.r-project.org/web/packages/gprofiler2/vignettes/gprofiler2.html>`_ and `pathview <https://bioconductor.org/packages/release/bioc/vignettes/pathview/inst/doc/pathview.pdf>`_ to generate Gene ontology (GO) result for Ψ-sites functional enrichment based on ``stopRatioFC`` of input rtsSeeker result files.

.. image:: /images/pseUfun.png
   :align: center


Input
------
Users should input gene IDs (proteins, transcripts, microarray IDs, etc), SNP IDs, chromosomal intervals or term IDs id to ``pseUfun`` QT widget, to construct Ψ-sites functional enrichment. If ``ADD`` button is clicked, then a new input text edit field will be added. Users can input multiple gene list and each gene list result will be outputed to the same target directory.

.. note:: All user input will be recorded in a plain text file with suffix ``_pseUfun_config.txt`` in psiFinder/config and help users to easily reload the previous config (by simply clicking ``CONFIG`` button).
