Quality Control
=================

.. role:: red

.. contents::
    :local:

psiFinder ``Quality Control`` utilized `cutadapt <https://cutadapt.readthedocs.io/en/stable/guide.html>`_ to control quality for input sequencing reads.
Users should choose to upload input files suitable for `cutadapt <https://cutadapt.readthedocs.io/en/stable/guide.html>`_ software.


.. tip:: **single-end**: Upload sequencing reads in ``fastq|fq|fastq.gz|fq.gz`` format from :red:`single-end` reverse transcription stop data.

.. image:: /images/QC_SE.png
   :align: center


.. tip:: **paired-end**: Upload sequencing reads in ``fastq|fq|fastq.gz|fq.gz`` format from :red:`paired-end` reverse transcription stop data.

.. image:: /images/QC_PE.png
   :align: center

Input
************************************
Users can choose to upload files with one of the format suffixes ``fastq|fq|fastq.gz|fq.gz`` for both CMC-input and CMC-treated groups. The ``Quality Control`` QT widget accept the argument of command-line adapter trimming tools `cutadapt <https://cutadapt.readthedocs.io/en/stable/guide.html>`_.

Merge paired-end reads
************************************
For paired-end data, psiFinder provides a ``Merge Reads`` panel to merge paired libraries before downstream analyses.

.. image:: /images/Merge_Reads.png
   :align: center

Collapse duplicated reads
************************************
The ``Collapse reads`` panel removes duplicated reads after quality trimming or merging, reducing redundant read records before alignment.

.. image:: /images/Collapse_reads.png
   :align: center

