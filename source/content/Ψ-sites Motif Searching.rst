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

.. code-block:: bash

   sites="/data/analysis/sites.bed"
   table="/data/analysis/sites_add_seq_group_uniq.txt"
   bash script/shell/findMotif.sh "$sites" "$table"

Use the **Motif output** path printed in the log. The default directory
ends in ``_findMotif_out``. If it already exists, the new job gets a
separate directory with a unique suffix. Allow space for each job's
temporary HOMER background.

Why is a logo missing?
-------------------------

Check the exit status and log first. If HOMER failed or background data
were invalid, resolve the reported problem before interpreting the run.

In a successful analysis, a motif can be present in the tables but absent
from the plot. To qualify for plotting, the motif must cover **position
11** of the 21-base sequence, have a U frequency **above 0.7** at that
position and have **more than 15** annotated sequences after deduplication.
Review the ``*_pssm_append_info.xlsx`` tables and the skip messages.
A run with no qualifying motifs can finish without an ``*_all_motif.pdf``.
