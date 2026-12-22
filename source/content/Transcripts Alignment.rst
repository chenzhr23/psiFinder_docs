.. _transcripts-alignment:

Transcript alignment with STAR
=================================

.. raw:: html

   <span id="input"></span>

Build an index for the assembly used by the experiment, then align the
control and treated reads against **the same index**. Run the examples from
the installation directory with the analysis environment active. Set the
quoted variables to paths on your machine.

.. image:: /images/Transcripts_Index_Alignment.png
   :align: center
   :alt: STAR genome index and read mapping settings

Build a genome index
-----------------------

Use a matching genome FASTA and gene annotation GTF. The reference
downloader creates a FASTA index (``.fai``). STAR also needs a directory
containing its own index files.

.. code-block:: bash

   genome="$PWD/snakemake/genome/hg38.fa"
   gtf="$PWD/snakemake/script/metagene/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"
   bash script/shell/2.0_STAR_index.sh -a 3 -b "$genome" -c "$gtf" -o "$index"

For a new full hg38 index, allow at least **40 GB of RAM** and **50 GB
of free disk** for the index. The preflight check considers available
memory limits and destination space. A severe shortfall below 28 GB
of memory or free space stops the build before STAR starts. Check WSL
or scheduler limits as well as host resources. For a Quick Start run,
see :ref:`the two STAR diagnostic logs <star-preflight-log>`.

The indexer adapts ``genomeSAindexNbases`` to the reference length, up to
14 for full hg38. A compatible Quick Start index can be reused. Avoid
mixing a reduced reference index with the full genome.

Align the libraries
----------------------

.. code-block:: bash

   bash script/shell/2.1_STAR_align.sh -a 3 -b "$index" \
       -d "$control" -e "$treated" -f "$out"

Here ``-a`` sets the number of threads. Use separate sample names before
``.fastq``, ``.fq``, ``.fasta`` or ``.fa``, optionally followed by ``.gz``.
Identical stems, including case-only differences, are rejected even when
the two files are in different directories.

Choose the BAM for site calling
----------------------------------

For both samples the script checks the coordinate-sorted genomic BAM
and the transcriptome BAM. For :doc:`Ψ-sites Identification` use
``*Aligned.sortedByCoord.out.bam``. Keep the sample names and the treatment
assignment together. A failed job can leave earlier successful files in
place, so verify completion before opening the results.
