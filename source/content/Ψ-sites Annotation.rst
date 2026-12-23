.. _sites-annotation:
.. _sites-file:

Annotating Ψ sites
=====================

.. raw:: html

   <span id="input"></span>

Use **Ψ-sites Annotation** to assign genomic features to candidate sites.
Keep the full psiFinder prediction BED with strand, signal and extended
sequence. The separate **reference** file is BED6. For human hg38, the
application supplies the file used below.

.. image:: /images/annotation.png
   :align: center
   :alt: Site evidence BED, annotation BED6 and mode in the annotation panel

.. _reference-annotation-file:

Run psiAnnotator
-------------------

Select :doc:`the analysis mode <Analysis modes>` before launching the job.
Use a copy of the site BED in its own directory. For an input called
``sites.bed``, the script also creates ``sites.bed6`` beside it. Give the
reference a different path.

.. code-block:: bash

   annotation_bed6="$PWD/script/data/hg38.genecode.v30.tRNA.snoRNA.miRNA.rmsk.exonFeatures.bed6"
   bash script/shell/4_psiAnnotator.sh "$sites" "$annotation_bed6" recommended

Use ``historical`` as the last argument for Paper reproduction.
Recommended groups by the full ``extendSeq`` including the marked site
``Y``. Historical grouping uses the sequence after ``Y``. Different
upstream contexts can therefore share a historical group.

.. _empty-annotation:

When no sites remain
-----------------------

Keep the prediction BED's original filename, including the model suffix
such as ``_svm_psi_prediction.bed`` or ``_ann_psi_prediction.bed``. An empty
BED contains no fields from which to infer the model's columns.

If annotation finishes with ``NO_RESULTS``, the representative BED is empty
and the TXT and XLSX tables contain their headers. Check the positive
prediction BED first. If it contains sites, check the reference assembly,
strand and feature overlaps. Use a fresh output directory so that an old
plot cannot be mistaken for a new result. For pipeline runs, check the
:ref:`Quick Start manifest <quick-empty>`.

For a run with no annotated sites, Quick Start skips the empty previews.
Follow **Run directory** in the completion message and look under
``snakemake/output/sites_annotation/`` for the comparison folder and
tables with column headers.

Choose the output for your next step
---------------------------------------

In :ref:`Quick Start <quick-previews>`, **psiAnnotator results** shows
``*_anno_stopRatioFC.txt`` for the current comparison. Scroll within the
window or copy the file path beside **Close** to open the full table.

.. list-table::
   :header-rows: 1
   :widths: 41 59

   * - File suffix
     - Use
   * - ``_anno.bed``
     - Site annotations for :doc:`Ψ-sites snoRNA Target Prediction`. Supply the original site BED as well.
   * - ``_anno_stopRatioFC.txt``
     - Review annotated locations and their reported signal.
   * - ``_add_seq_group_uniq.txt``
     - Representative annotations with sequence context for :doc:`Ψ-sites Motif Searching`.
   * - ``_group_members.tsv``
     - Follow each member back to its locus and selected representative.
   * - ``_representatives.tsv``
     - Inspect the retained row, selection rule, number of loci and ambiguity flags.
   * - ``_loci.tsv``
     - Recover locus-level assignments when a sequence maps to multiple sites.
   * - ``_uniq_chrloc.txt`` and ``_uniq_seq.txt``
     - Compare coordinate-based or sequence-based identifiers in :doc:`Companion tools`.

A representative sequence can occur at multiple genomic loci or overlap
more than one gene. Inspect ``n_loci``, ``n_genes`` and ``ambiguous`` before
assigning a gene to an enrichment list.
