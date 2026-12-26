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

.. _motif-minimum:

Check how many sequences entered the search
----------------------------------------------

Open ``motif_input.tsv`` in the **Motif output** directory. Compare
``eligible_sequences`` with ``minimum``. The search requires **at least
30 sequences after filtering and deduplication**. Counting the input
BED rows alone can overestimate the number available.

* With 29 eligible sequences, the status is ``INSUFFICIENT_INPUT``.
  findMotif exits with code 2 before starting HOMER. Check the input
  filters and use a larger set of distinct eligible sequences.
* With 30 eligible sequences, the status is ``ELIGIBLE`` and the search
  can start. Check the final log for completion. A separate threshold
  applies to each motif at the plotting step.

.. _motif-seed:

Repeat a search with the same background settings
----------------------------------------------------

findMotif uses seed **42** by default for HOMER background sampling.
To choose a seed, set ``PSIFINDER_MOTIF_SEED`` to an integer from 0 to
2147483647. For example, to test another background with the inputs above,
run the following command from the installation directory.

.. code-block:: bash

   PSIFINDER_MOTIF_SEED=43 bash script/shell/findMotif.sh "$sites" "$table"

For the graphical interface, launch ``PSIFINDER_MOTIF_SEED=43 ./psiFinder``
from the same terminal. The setting applies to that launch.

Keep the BED, annotation table, reference genome, HOMER and Perl versions
fixed for comparisons. In each ``*_HomerGenomeResults/`` directory, save
``sampling.tsv`` with the results. It records the seed, Perl version,
sampler calls, HOMER options and SHA-256 digests of ``target.fa`` and
``background.fa``. Compare the digests for the same region across runs.
A different background can change the motifs and the number of plots.
Earlier releases may have sampled a different background.

.. _motif-counts:

Read the motif counts
-------------------------

``lnP`` is the natural logarithm of the scanner P value. A more negative
value means a smaller P value. Three counts answer different questions.

* **Scanner test.** Compare ``testTargetCount / testTargetTotal`` with
  ``testBackgroundCount / testBackgroundTotal``. Use these fractions
  with ``testPercentage``, ``testFoldChange`` and ``lnP``.
* **Observed IDs.** Sum ``inObservedCount`` for a motif, direction and
  distance to recover ``observedTargetIDs``. A repeated ID counts once
  at that distance. This count can differ from the scanner numerator.
* **Plotted sequences.** Rows with ``inPlotCount=1`` count distinct
  annotated ``extendSeq`` values. Their total is ``annotatedSequences``,
  used for the biotype plot and for selecting the mRNA subset.

The all-position scan reports ``positionsInAllHits`` and
``multiPositionIDs``. Missing coverage is marked ``NA``.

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
