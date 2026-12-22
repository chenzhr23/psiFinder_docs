.. _sites-mirna-target-prediction:

miRNA target prediction with MIscan
======================================

.. raw:: html

   <span id="input"></span>

Choose **Tools → MIscan** to scan sequence windows around Ψ sites with
miRanda. A match indicates a candidate miRNA interaction within a
window. The scan alone cannot establish that modification changes binding.

.. image:: /images/MIscan.png
   :align: center
   :alt: New MIscan dialog with score 140, energy −10, scaling 4 and strict seed pairing off

.. _miranda-core-algorithm-parameters:

Supply stranded sites
------------------------

Use a tab-separated BED with at least six columns. Field 6 must be
``+`` or ``-``. Supply miRNA sequences in FASTA and a matching reference
genome. For a one-base site, adding ten bases on each side gives a
21-base window. The sequence is extracted in the target's orientation.

.. _miscan-settings:

Check the scoring settings
-----------------------------

A new window starts with a **score threshold of 140**, an **energy
threshold of −10 kcal/mol** and a **scaling parameter of 4**. By default,
**Demand strict 5′ seed pairing** is unchecked.

.. warning::

   Loading a configuration restores its saved values. Older versions
   could save all three numbers as zero. If MIscan warns about this
   combination, check the values before clicking **START**. The warning
   leaves them unchanged. To use the current defaults, enter ``140``,
   ``-10`` and ``4`` and clear the strict pairing checkbox. Rerun any
   scans that used unintended settings.

To match the new window, set ``sites`` to your BED path and run the
following command from the installation directory. It uses the bundled
human miRNAs. The last four arguments specify score, energy, scaling
and strict seed pairing, in that order.

.. code-block:: bash

   genome="$PWD/snakemake/genome/hg38.fa"
   bash script/shell/MIscan.sh "$sites" script/data/human_mirna.fa \
       "$genome" 140 -10 4 false

If your analysis specifies a score of 130, replace ``140`` with ``130``.
Use ``true`` for strict pairing. Record all four settings when comparing runs.

Interpret the 11-column result
---------------------------------

Open ``*_miRNAtarget.txt`` for the tab-separated results and retain the
raw ``*_miRNAtarget.out``. The interface and exported table use the same
field order.

.. code-block:: text

   Seq1  Seq2  Tot Score  Tot Energy  Max Score  Max Energy  Strand  Len1  Len2  Positions  scan_index

* ``Seq1`` is the miRNA identifier without the FASTA marker. ``Seq2``
  identifies the target window and includes its genomic strand.
* **Column 7** (``Strand``) contains the genomic strand from the window
  BED and is checked against the FASTA identifier. Opposite strands at
  the same coordinates are distinct targets.
* **Column 11** (``scan_index``) preserves the numeric scan order that
  miRanda 3.3a labels Strand in the raw output. Reordering targets can
  change this index. Use identifiers and coordinates to compare runs.

The example table below includes scores as low as 130. A new scan
with the default score threshold of 140 will exclude those lower scores.

.. image:: /images/MIscan_results.png
   :align: center
   :alt: MIscan results in the desktop table with genomic strand and numeric scan index

If an older processed table has numbers in the Strand column, rerun MIscan
from the original inputs. A valid zero-hit table contains just the header.
Before replacing files, MIscan checks scan counts, raw hits and the staged
table. For a failed run, inspect the message and available space. Keep
any reported recovery directory until you have verified the earlier files.
