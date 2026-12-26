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

.. _star-modes:

Choose an index for full hg38
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For the supplied reference, the desktop, Quick Start and command-line
indexer use ``PSIFINDER_STAR_INDEX_MODE=auto``. A detected memory limit
below 28 GB selects compact mode. This decision concerns a **new** build.
Quick Start reuses a compatible existing index. For a different mode,
use an empty index directory or a separate installation for Quick Start.

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Mode
     - Resources for the supplied hg38 FASTA
   * - Standard
     - Plan for 40 GB RAM and 50 GB free disk. The checks require at
       least 28 GB each of total RAM, available RAM and free disk.
   * - Compact
     - Allow at least 16 GB RAM, 15 GB available RAM, 19 GB of available
       RAM plus free swap combined, and 32 GB free disk.

One GB here is 1,000,000,000 bytes. Check the limits visible to Linux
and, on WSL2, the host drive holding the virtual disk and swap. Run one
full build at a time. Choose a Linux filesystem that supports hard links.
To request compact mode, run the following **before** starting the
application or running the index command above.

.. code-block:: bash

   export PSIFINDER_STAR_INDEX_MODE=compact

Use ``standard`` to request a dense index or ``auto`` to restore automatic
selection. Compact mode indexes the full FASTA with a 12-base prefix
and suffix array stride 3, then adds splice junctions from the GTF.
The 12 GB sorting budget does not limit peak process memory. Check
``psiFinder.genome.log`` and ``Log.out`` for the two stages.
For Quick Start, see :ref:`star-preflight-log`.

For the supplied hg38 FASTA and GENCODE v32 GTF, the indexer maps
versioned accessions to matching UCSC names in a temporary annotation.
Check ``psiFinder.annotation.tsv`` for direct matches, aliases and excluded
sequences absent from the FASTA. The original references are preserved.
Custom annotations retain their own names.

Standard mode uses a 14-base prefix for hg38. Compact alignment uses
up to three threads and a 1.5 GB BAM sorting budget. Sparse indexing
can affect individual alignments and mapping time. Use the same index
for all samples in a comparison. For historical runs, retain the original
index, STAR version and mapping parameters.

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
