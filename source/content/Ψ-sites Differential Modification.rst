.. _sites-differential-modification:

Differential modification with pseUdiff
==========================================

.. raw:: html

   <span id="input"></span>

Use **Tools → pseUdiff** to compare RT-stop signals between two groups.
Each file represents one biological replicate. Each replicate already
contains information from its own treated and control libraries.
Do not place the two BAMs for a single sample into the two groups.

.. image:: /images/Differential_Modification.png
   :align: center
   :alt: Replicate groups, analysis mode, thresholds and output directory in pseUdiff

Set up the comparison
------------------------

#. Give each group a distinct name. Group 1 is the reference. For
   ``Day0`` and ``Day4`` the contrast is **Day4 minus Day0**. A positive
   log2 fold change indicates a higher fitted signal in Day4.
#. Choose full psiFinder evidence files with the same assembly and
   field layout. Use BED throughout or TXT throughout. Avoid commas
   in filenames. Duplicate paths and empty files are rejected.
#. Choose **Recommended** or **Paper reproduction**. Check the thresholds
   after switching mode or loading a saved form.
#. Set the output directory and start the analysis. Save the design,
   observations and thresholds with the results.

.. _option:
.. _up-log2fc:
.. _down-log2fc:
.. _p-value:
.. _min-fold:

What enters the model?
-------------------------

The model compares stranded intervals and their full sequence context.
The limma fit uses ``log2(signal + 0.001)``. The estimate measures the
change in RT-stop signal. It does not directly estimate the fraction
of molecules carrying Ψ.

.. list-table::
   :header-rows: 1
   :widths: 28 36 36

   * - Setting
     - Recommended
     - Paper reproduction
   * - Signal
     - ``stopRatioFC``
     - ``foldChange``
   * - Missing observation
     - Missing value (``NA``)
     - Zero
   * - Selection
     - At least two valid observations per group by default
     - Historical fold filter
   * - Significance
     - ``adj.P.Val`` < 0.05 (Benjamini–Hochberg)
     - ``P.Value`` < 0.01 (nominal)
   * - Effect
     - ``logFC`` > 1 or ``logFC`` < −1
     - ``logFC`` > 1 or ``logFC`` < −1

Recommended mode applies multiple-testing adjustment before representative
selection and the optional minimum fold filter. A minimum coverage of 0
disables the extra cutoff. Zero coverage still counts as invalid in this
mode. Filling missing values with zero in historical analyses can make
group-specific effects appear larger.

Run the same design in both modes
------------------------------------

Use comma-separated file lists with one path per replicate. Substitute
your own paths. The numeric arguments after the file lists set upper and
lower log2 fold-change cutoffs, the significance cutoff and the optional
minimum fold. The last three arguments select the mode, minimum replicates
and minimum coverage in both libraries.

.. code-block:: bash

   group1="/data/day0_r1.bed,/data/day0_r2.bed,/data/day0_r3.bed"
   group2="/data/day4_r1.bed,/data/day4_r2.bed,/data/day4_r3.bed"
   out="$HOME/psi-results/diff"
   bash script/shell/pseudiff.sh Day0 Day4 "$group1" "$group2" \
       1 -1 0.05 0 "$out" recommended 2 0
   bash script/shell/pseudiff.sh Day0 Day4 "$group1" "$group2" \
       1 -1 0.01 0 "$out" historical 2 0

Explicit modes put the two runs in ``recommended/`` and ``historical/``
under the chosen output directory.

Audit the results
--------------------

Start with ``*_analysis.tsv`` and ``*_design.tsv``. Check the mode, signal,
adjustment and sample assignment. Use ``*_observations.tsv`` to trace
coverage and valid counts. The ``*_group1_only.tsv``, ``*_group2_only.tsv``
and ``*_insufficient.tsv`` tables identify sites outside the quantitative
comparison in Recommended mode.

Use the results and threshold tables to verify selection before interpreting
the volcano plot. Review ``*_group_members.tsv``, ``*_representatives.tsv``
and ``*_loci.tsv`` for sites that share sequence context or map to more than
one gene. See :doc:`Analysis modes`.
