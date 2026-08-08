snakemake pipline
===========================



.. role:: red

.. contents::
    :local:

For a quick start of Ψ-sites data analyses, we developed a snakemake pipline and designed corresponding QT widget for easy running.

.. image:: /images/Quick_start.png
   :align: center

Input
------

Select Genome
**************
Current version of psiFinder snakemake pipline mainly support :red:`Group: Mammal->Genome: Homo_sapiens->Assembly: hg38`, more support for other species will coming soon.


Data upload
**************
Users should ``browse`` and locate ``fastq|fasta fastq.gz/fasta.gz fq/fa fq.gz/fa.gz`` file for both CMC-input and CMC-treated samples.

-  If ``Barcode removal`` is checked, it will enable 5'/3' barcode setting, remove ``LENGTH`` (`cutadapt <https://cutadapt.readthedocs.io/en/stable/guide.html>`_) bases from reads.
-  If ``Adapter removal`` is checked, it will enable 5'/3' adapter setting, sequence of an adapter ligated to the 5'/3' end will be cutadapt.

Basic analyses
**************
Current version of psiFinder snakemake pipline provides four basic analysis module of Ψ-sites: (1) identification; (2) annotation; (3) distribution; (4) snoRNA-guided target.

Mode options
**************
Different mode options are provided for selection on SVM/ANN/User-defined approaches.

Filter threshold
***********************
If User-defined ``Mode options`` is checked, then ``Filter thresholds`` is enable to customize the threshold of the six key metrics.

.. note:: All user input will be recorded in a plain text file with suffix ``_quickstart_config.txt`` in psiFinder/config and help users to easily reload the previous config (by simply clicking ``CONFIG`` button).
