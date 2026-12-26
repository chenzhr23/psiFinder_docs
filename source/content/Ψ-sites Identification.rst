.. _sites-identification:

Ψ-site identification
========================

Use the **Ψ-sites Identification** tab to quantify reverse-transcription
stops in the treated library relative to the control. Start with matching
coordinate-sorted BAMs from :doc:`Transcripts Alignment`. Check which
sample is assigned to **input** and which to **treat**.

.. contents:: On this page
   :local:
   :depth: 1

Prepare the evidence
-----------------------

.. raw:: html

   <span id="input"></span>

Choose the reference FASTA, the input BAM, the treated BAM and a writable
output BED. Supply a BED12 gene annotation for gene-aware analysis. Keep
the FASTA index (``.fai``) next to the FASTA. The bundled BED12 is for hg38.

.. image:: /images/identification.png
   :align: center
   :alt: Reference, control BAM, treatment BAM, output BED and identification settings

Model 0 scans the genome, model 1 uses gene annotations and model 2
requests both. In gene-aware mode the interface looks for a BED12 with
the FASTA stem, then the bundled human BED12 for hg38. If prompted,
choose the matching annotation.

.. _customize-psifinder-argument:

.. _search-psi-sites:
.. _skip-read-with-soft-clip:
.. _normalized-reads-to-the-locus-number:
.. _keep-duplication:

Identification options
----------------------

.. raw:: html

   <span id="option"></span>

* ``-U`` enables the Ψ-site search. ``-s`` requests strand-specific
  analysis. Uppercase ``-S`` skips reads with soft clipping.
* ``-n`` normalizes reads by the number of loci. ``-c`` keeps duplicates.
* ``-t`` and ``-r`` set the minimum tag count and reads per million.
  ``-f`` sets the minimum fold change. ``-m`` sets the minimum ratio of
  stop tags to mean tags.
* ``-w`` sets the sequence window. Use ``-l`` and ``-L`` to set minimum and
  maximum read lengths.

The following example uses gene mode and the bundled hg38 annotation.
Set ``control_bam``, ``treated_bam`` and ``out`` to your paths. Review the
thresholds for your dataset. To check all engine options, use
``script/bin/psiFinder --help`` from the installation root.

.. code-block:: bash

   genome="$PWD/snakemake/genome/hg38.fa"
   genes="$PWD/script/data/hg38.gencode.v30.tRNA.refseqNcRNA.geneAnno.bed12"
   mkdir -p "$out"
   bash script/shell/3.0_psiFinder.sh -g "$genome" -- \
       script/bin/psiFinder --gene "$genes" --fa "$genome" --fai "$genome.fai" \
       --input "$control_bam" --treat "$treated_bam" \
       -p 1.5 -t 5 -r 0.05 -M 1 -f 1 -m 0 -s -n -w 20 -o "$out/sites.bed"

Check the selected BED and the record under ``runs/normal-*/``.
A header-only BED can represent a successful run with no candidates.
The header ends with ``extendSeq``. A gene-mode record has 39 columns,
including gene annotation. A 36-column record lacks the three gene fields.
Keep the full gene-mode evidence for modules that require it.

.. _get-all-psi-information:
.. _plot-roc:
.. _roc-receiver-operating-characteristic:

Get All and ROC
------------------

**Get All** produces an overall evidence table and a filtered subset.
ROC requires both reference-matching and control candidates after
filtering. With only one class, the program reports the two counts and
stops before plotting. A control has no match in the selected reference.
It can still contain a modification. Record the reference denominator
and the matched, unique stranded coordinates. A chr21 comparison against
a genome-wide list cannot measure genome-wide sensitivity.

**Plot ROC** evaluates thresholds against reference labels and writes
``*_ROC_psi_prediction.bed``. The ROC rule uses the metric with the best
F1 score. Evaluate the reference set and the selected cutoff before
interpreting the candidate list.

.. important::

   Get All and ROC take the **treated** BAM before the **control** BAM.
   The SVM and ANN training wrappers take the **control** first.

.. code-block:: bash

   bash script/shell/get_all.sh "$genome" "$treated_bam" "$control_bam" "$out/all.bed"
   bash script/shell/3.1_psiFinder_roc.sh "$genome" "$treated_bam" "$control_bam" "$out/roc.bed"

Check the current run log before opening ``*_all.bed`` and ``*_filt.bed``.
Get All checks engine counts and the filtered subset before replacing
output files. Inspect any recovery directory reported on failure.

.. _identify-sites-using-different-approaches:

Train or apply a classifier
------------------------------

Use the total RNA panels to build a model from the two BAMs or apply
a saved model to a compatible evidence BED. The training wrappers use
bundled human reference sites. Review the evaluation plots and retain
the model with the settings used to build it.

.. _svm-tuning:
.. _svm-support-vector-machine:

SVM
~~~~~~

.. code-block:: bash

   bash script/shell/svm.sh "$control_bam" "$treated_bam" "$genome" "$out/svm.bed"
   bash script/shell/svm_predict_totalRNA.sh "$out/sites.bed" "$out/svm_svm_model.rds"

Training saves ``*_svm_model.rds``. Inspect ``*_tuning.tsv`` for the
cross-validation error at each combination of cost and gamma. In Quick
Start, look under ``snakemake/output/svm/<comparison>/`` in the run directory.

If the errors are all equal, ``*_tmodel_plot.pdf`` shows a point for each
parameter pair and marks the pair selected by ``tune()``. The same view
shows finite errors on an incomplete grid. Training can finish with a
flat grid if a valid model exists. A tie gives no evidence that one pair
performs better. Review the evaluation plots before using the model.

Prediction writes ``*_svm_total_prediction.bed`` for all scored sites and
``*_svm_psi_prediction.bed`` for calls meeting both ``P(psi) >= 0.5``
and ``foldChange > 2``. Older standalone predictions filtered the total
file by fold change as well. Compare the same export across runs.
If the second file is
empty, :ref:`check the annotation status <empty-annotation>`.

.. image:: /images/SVM.png
   :align: center
   :alt: SVM training and prediction controls

.. _ann-artificial-neural-network:

ANN
~~~~~~

.. code-block:: bash

   bash script/shell/ann.sh "$control_bam" "$treated_bam" "$genome" "$out/ann.bed"
   bash script/shell/ann_predict_totalRNA.sh "$out/sites.bed" "$out/ann_ann_model.rds"

Look for ``*_ann_model.rds`` and ``*_ann_psi_prediction.bed``.
This build provides total RNA training only.

.. image:: /images/ANN.png
   :align: center
   :alt: ANN training and prediction controls

.. _user-defined-customize-key-thresholds:

User-defined thresholds
--------------------------

Open **User-defined** to apply six thresholds to a psiFinder evidence
BED. The positional arguments after the BED, in order, are
``treatPreRpmFold``, ``preRpmFoldRatio``, ``treatAfterRpmFold``,
``afterRpmFoldRatio``, ``treatStopRatio`` and ``stopRatioFC``.

.. image:: /images/principle.png
   :align: center
   :alt: Diagram of the six RT-stop metrics used for threshold selection

.. code-block:: bash

   bash script/shell/user_defined.sh "$out/sites.bed" \
       "$pre" "$pre_ratio" "$after" "$after_ratio" "$stop" "$stop_ratio"

The filter checks the reference base and coverage before applying all
six cutoffs. Inspect ``*_user_defined_psi_prediction.bed`` and the evaluation
report. Pass the candidate BED, with its evidence columns intact, to
:doc:`Ψ-sites Annotation`.
