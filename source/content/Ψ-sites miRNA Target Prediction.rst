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
   :alt: MIscan site BED, miRNA FASTA, genome FASTA and scoring controls

.. _miranda-core-algorithm-parameters:

Supply stranded sites
------------------------

Use a tab-separated BED with at least six columns. Field 6 must be
``+`` or ``-``. Supply miRNA sequences in FASTA and a matching reference
genome. For a one-base site, adding ten bases on each side gives a
21-base window. The sequence is extracted in the target's orientation.

The following example uses the bundled human miRNAs. The last four
arguments set score threshold, energy threshold, scaling factor and
strict 5′ seed pairing.

.. code-block:: bash

   genome="$PWD/snakemake/genome/hg38.fa"
   bash script/shell/MIscan.sh "$sites" script/data/human_mirna.fa \
       "$genome" 130 -10 4 false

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

.. image:: /images/MIscan_results.png
   :align: center
   :alt: MIscan results in the desktop table with genomic strand and numeric scan index

If an older processed table has numbers in the Strand column, rerun MIscan
from the original inputs. A valid zero-hit table contains just the header.
Before replacing files, MIscan checks scan counts, raw hits and the staged
table. For a failed run, inspect the message and available space. Keep
any reported recovery directory until you have verified the earlier files.
