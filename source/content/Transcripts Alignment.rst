Transcripts Alignment
====================================

.. contents::
    :local:

psiFinder ``Transcripts Alignment`` utilized `STAR <https://physiology.med.cornell.edu/faculty/skrabanek/lab/angsd/lecture_notes/STARmanual.pdf>`_ to map sequencing reads to reference genome location and consist of two parts:

-  ``Generating genome indexes``
-  ``Running mapping jobs``

.. image:: /images/Transcripts_Index_Alignment.png
   :align: center


Input
*************************
Firstly, upload downloaded genome sequence and annotation file to build genome indexes. Next, locate the directory where your indexes were generated, and ``browse`` the syntropic read (the sequencing reads with the same strand direction as the genome) file for both CMC-input and CMC-treat samples. Finally, output file will be generated at the target out directory.
