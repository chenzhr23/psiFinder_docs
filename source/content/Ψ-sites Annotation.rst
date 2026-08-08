Ψ-sites Annotation
=====================

.. contents::
    :local:


psiFinder ``Ψ-sites Annotation`` was developed with a core C program--``psiAnnotator``, for Ψ-sites annotation.

.. image:: /images/annotation.png
   :align: center

Input
---------------------------------------------
Users should choose to upload files (i.e. psiFinder result) in bed format to generate non-redundant Ψ-sites and get corresponding annotation files.

Ψ-sites file
****************
``--bed`` option require a bed/bam file, e.g. psiFinder result in bed format.

reference annotation file
******************************
``--anno`` option require a annotation file in bed6 format, default psiFinder provides a build-in annotation file named ``hg38.genecode.v30.tRNA.snoRNA.miRNA.rmsk.exonFeatures.bed6``
