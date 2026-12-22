.. _sites-motif-searching:

Motif searching with findMotif
=================================

.. raw:: html

   <span id="input"></span>

Choose **Tools → findMotif** to examine sequence motifs around candidate
sites. Prepare two matching files from the **same analysis**.

* Supply the site BED as the first input.
* Supply ``*_add_seq_group_uniq.txt`` from :doc:`Ψ-sites Annotation`
  as the second input. It must contain ``name``, ``gene_feature``,
  ``gene_biotype`` and ``extendSeq``. A genome FASTA cannot replace this table.

Run the search
-----------------

For human hg38 data, :ref:`download the references <reference-download>`
before the search. The mRNA plots use ``snakemake/genome/hg38.fa``,
the GENCODE v32 GTF in ``snakemake/script/metagene/`` and the bundled
hg38 feature BED6. Run from the installation directory with the
analysis environment active.

.. code-block:: bash

   sites="/data/analysis/sites.bed"
   table="/data/analysis/sites_add_seq_group_uniq.txt"
   bash script/shell/findMotif.sh "$sites" "$table"

Use the **Motif output** path printed in the log. The default directory
ends in ``_findMotif_out``. If it already exists, the new job gets a
separate directory with a unique suffix. Allow space for each job's
temporary HOMER background. Look in ``full_gene_HomerGenomeResults/``
inside that directory for the workbook, motif figures and mRNA profiles.

Why is a logo missing?
-------------------------

Check the exit status and log first. If HOMER failed or background data
were invalid, resolve the reported problem before interpreting the run.

In a successful analysis, a motif can be present in the tables but absent
from the plot. To qualify for plotting, the motif must cover **position
11** of the 21-base sequence, have a U frequency **above 0.7** at that
position and have **more than 15** annotated sequences after deduplication.
Review ``*_findMotif_pssm_append_info.xlsx`` and the skip messages.
A run with no qualifying motifs can finish without an ``*_all_motif.pdf``.

.. _motif-mrna:

Find the mRNA distribution plots
-----------------------------------

For each plotted motif, findMotif keeps one row per ``extendSeq`` value
and counts rows with ``gene_biotype`` equal to ``mRNA``. With fewer than three such
sequences, it skips the distribution plots for that motif. The logo
can still appear in ``*_all_motif.pdf``.

With **at least three** such sequences, findMotif saves ``*_mRNA.bed``
and runs :doc:`MetaGene <Ψ-sites Distribution>` in **Recommended** mode.
It selects whole transcripts whose exons overlap the sites on the same
strand. The two profiles are separate from the merged motif PDF.

* ``*_mRNA_metagene_pseudoU_standard.pdf`` shows the standard distribution.
* ``*_mRNA_metagene_pseudoU_norm_length.pdf`` shows the length-normalized
  distribution.

Wait for findMotif to finish before collecting the files. If it reports
``mRNA MetaGene plots incomplete`` (exit status 3), keep the workbook
and primary plots. Check the reported reference path and, if the
individual job started, its ``*_metagene.log``. Restore missing references
or resolve the reported error, then rerun findMotif and use the new
**Motif output** directory.
