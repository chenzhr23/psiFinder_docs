.. _sites-and-snorna-interaction:

Viewing snoRNA–target interactions in SnoTar
===============================================

.. raw:: html

   <span id="input"></span>

Open **Tools → SnoTar** to inspect a prediction made by
:doc:`psiACAscan <Ψ-sites snoRNA Target Prediction>`.
The viewer uses the reported duplex and **Modified Score**.
It does not rescan or optimize the interaction.

Choose the records to display
--------------------------------

* ``*_fa.out`` opens the raw psiACAscan predictions.
* ``*_pseudoU.csv`` opens the full CSV export.
* ``*_pseudoU_high_confidence.csv`` restricts the view to the records
  retained by the selected analysis mode.

.. image:: /images/snoRNA_target_interaction.png
   :align: center
   :alt: SnoTar file browser and prediction controls

Read a diagram
-----------------

Click **Browse** and open the results. **Previous** and **Next** move
through valid records in file order. To go directly to a record, enter
its prediction number and select **Search**. Prediction numbers follow the input
order regardless of score.

.. image:: /images/snoRNA_target_interaction_raw.png
   :align: center
   :alt: Example raw psiACAscan record with reported guide, target, base pairs, modified score and snoRNA structure

Check the guide ID, target ID, strand and modified score against the selected
record. The guide and target run in opposite directions. Read the pairing
marks together with the duplex text. The lower panel provides the snoRNA
sequence and structural context. A different annotation or filter can
change which records appear at a given position. Compare identifiers
and sequences across files.

Export one or many predictions
---------------------------------

Use **Save as PDF** or **Save as PNG** for the displayed record.
**Batch PDF** writes a separate PDF for each valid prediction in the
loaded file. To export only representative pairs, first open the
Recommended high-confidence CSV.

Exports go beside the input. Use a writable directory and back up previous
exports before repeating a job with the same filenames. Compare the
number of output diagrams with the number of records in the file you
actually opened, rather than the number of distinct RNA targets.
