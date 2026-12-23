.. _sites-snorna-target-prediction:

Predicting snoRNA targets with psiACAscan
============================================

.. raw:: html

   <span id="input"></span>

Use **Ψ-sites snoRNA Target Prediction** to scan candidate target sequences
for H/ACA guide interactions. Keep the original predictions alongside any
filtered table so individual duplexes can be checked in
:doc:`SnoTar <Ψ-sites and snoRNA Interaction>`.

.. image:: /images/snoRNA_target_prediction.png
   :align: center
   :alt: Candidate sites, matched annotation and guide FASTA for psiACAscan

Match the three inputs
-------------------------

#. Use the original tab-separated site BED with at least 39 fields,
   ``+`` or ``-`` in field 6 and the extended sequence in field 39.
#. Select its matching ``*_anno.bed`` from :doc:`Ψ-sites Annotation`.
   A feature annotation BED6 by itself does not contain these site assignments.
#. Select the guide FASTA. The bundled human file ends in ``.collapse.fa``.

Run from the installation directory with the analysis environment active.
Replace the example BED path. Use a separate copy for each mode.

.. code-block:: bash

   sites="/data/analysis/sites.bed"
   sites_anno="${sites%.bed}_anno.bed"
   guides="$PWD/script/data/human_hg38_snoRNABase_snoDB_rmRepeat.collapse.fa"
   bash script/shell/5_psiACAscan.sh "$sites" "$sites_anno" "$guides" recommended

From predictions to high-confidence pairs
--------------------------------------------

The raw ``*_fa.out`` retains the scanner predictions in both modes.
The high-confidence subset requires all three conditions.

* ``Modified_score`` ≥ 15
* ``PairNum`` ≥ 9
* ``total_UnPair`` ≤ 2

**Recommended** groups qualifying rows by the complete ``extendSeq``
and ``ACA_id``. It prefers higher modified score, more paired bases, fewer
unpaired bases and higher target score, with location and annotation
as further ordering keys. **Paper reproduction** (``historical``) keeps
individual qualifying rows in the high-confidence export.

Count and inspect the results
--------------------------------

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - File suffix
     - Contents
   * - ``_pseudoU.csv``
     - Predictions for browsing in SnoTar
   * - ``_pseudoU_high_confidence.csv``
     - Selected records for the chosen mode
   * - ``_pair_members.tsv``
     - Qualifying rows and a representative flag
   * - ``_sequence_pairs.tsv``
     - One row for each retained sequence–guide pair
   * - ``_pair_counts.tsv``
     - Mode, high-confidence row count, unique pairs and unique targets

For example, one target sequence matched to two guides contributes two
pairs but one target. The RNA-class pie chart counts distinct target
sequences with recognized classes. Its denominator can therefore differ
from the number of exported pairs. If no recognized targets are available,
the log explains why the chart was skipped.

In :ref:`Quick Start <quick-previews>`, the **psiACAscan results** window
previews ``*_pseudoU.txt`` before the high-confidence filter. Scroll across
to see additional columns or copy the path beside **Close**. Check
``*_pair_counts.tsv`` for the high-confidence count.

When there are annotated sites but no snoRNA predictions, acknowledge
**0 snoRNA-target predictions** to continue to the PUSscan results.
A run with :ref:`no annotated sites <quick-empty>` instead gives one
completion message for the whole run.

The high-confidence TXT export flattens internal line breaks and tabs.
Use the raw OUT or CSV for duplex viewing. A successful rerun with the
same prefix replaces earlier outputs and removes obsolete optional plots.
Predictions prioritize candidate interactions for follow-up.
