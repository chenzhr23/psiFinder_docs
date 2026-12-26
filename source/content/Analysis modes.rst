Choosing an analysis mode
============================

Choose **Recommended** for a new analysis. Choose **Paper reproduction**
to apply the earlier counting and filtering rules to an existing study.
To reproduce a published number, also match the original data, references,
sample design and thresholds. Changing the mode alone cannot recover those inputs.

Which results change?
------------------------

.. list-table::
   :header-rows: 1
   :widths: 24 39 37

   * - Decision
     - Recommended
     - Paper reproduction
   * - Annotation grouping
     - Complete ``extendSeq`` including ``Y`` and both flanks
     - Sequence following ``Y``
   * - MetaGene and CodonPre
     - Longest eligible spliced transcript per site, strand and gene
     - First candidate per coordinate in annotation order, with the original downstream filters
   * - High-confidence snoRNA targets
     - One record per full sequence and ``ACA_id``
     - Individual qualifying rows
   * - Differential signal
     - ``stopRatioFC``, missing observations remain missing
     - ``foldChange``, missing observations filled with zero
   * - Differential selection
     - At least two valid replicates per group by default, BH-adjusted P < 0.05
     - Historical fold filter, nominal P < 0.01
   * - Command or YAML value
     - ``recommended``
     - ``historical``

Both differential presets use an absolute log2 fold change greater than 1.
Choose the mode **before** editing thresholds. Inspect the values again
after loading an old form, which can retain its previous thresholds.

Choose the mode at the point of analysis
-------------------------------------------

* **Quick Start** uses ``analysis_mode`` in YAML. New jobs default to
  ``recommended``. A YAML file without the key follows historical rules.
* **psiAnnotator** and **psiACAscan** accept the mode as the last positional
  argument. **MetaGene** and **CodonPre** use ``-M``. Older transcript-analysis
  forms without a mode open in Paper reproduction.
* **pseUdiff** accepts a mode after the output directory. See
  :doc:`Ψ-sites Differential Modification` for the remaining arguments.

For a comparison, copy the original site BED into two separate writable
directories before running the standalone tools. Use a consistent mode
throughout each analysis. Annotation, transcript analysis and scanning
write alongside the input, so rerunning a prefix can replace earlier outputs.

Transcript checks in v1.0.0
-------------------------------

MetaGene and CodonPre check that transcript length and the six segment
endpoints are positive integers in both modes. A gene name starting with
``NA``, such as ``NASP``, is retained when its intervals are complete.
Regenerate distance and codon tables to include these sites. This fix
can affect older **Paper reproduction** results even when the transcript
selection rule is the same.

Read the right count
-----------------------

A genomic locus, a representative sequence and a sequence–guide pair answer
different questions. For example, one sequence assigned to two guides
contributes two pairs. If that sequence also maps to three loci, the
number of genomic matches can be higher still.

Use :doc:`the annotation audit tables <Ψ-sites Annotation>` to trace loci,
:doc:`the pair tables <Ψ-sites snoRNA Target Prediction>` to count guides,
and :doc:`the differential analysis tables <Ψ-sites Differential Modification>`
to check which observations entered a comparison.
