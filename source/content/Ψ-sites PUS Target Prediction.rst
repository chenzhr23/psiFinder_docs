.. _sites-pus-target-prediction:

PUS target prediction with PUSscan
=====================================

Use the **Ψ-sites PUS Target Prediction** panel to apply the bundled
classifier or build a classifier with labelled sequences. A prediction
assigns a candidate enzyme class based on sequence context. It is not an
experimental enzyme–substrate assignment.

.. image:: /images/PUS_target_prediction.png
   :align: center
   :alt: PUSscan model training and prediction controls

In :ref:`Quick Start <quick-previews>`, select **Ψ-sites Targets** to run both
target predictors. The **PUSscan results** window shows enzyme predictions
for the named comparison. Copy the path beside **Close** to open the full
``overall_multinomialnb_model_prediction.txt`` table. A scan with zero
snoRNA pairs can still produce PUS predictions. If there are
:ref:`no annotated sites <quick-empty>`, Quick Start skips both previews.

.. _pus-windows:

Prepare a sequence table
---------------------------

.. raw:: html

   <span id="input"></span>

Training and prediction accept a tab-delimited table with either
``extendSeq_20nt`` or ``Y_extendSeq_20nt``. If both are present, PUSscan
uses ``Y_extendSeq_20nt``. Keep one row per example and retain the
identifiers needed to match predictions back to sites.

Each window must contain **41 bases**. Use A, C, G, T, U or N for
the 20 flanking bases on each side. Position **21** may be T, U or Y
under either column name. PUSscan converts letters to uppercase and
replaces the central base with Y before computing sequence features.

* **Training** requires a nonempty ``class`` label on every row. An
  invalid window stops training. Correct the reported rows and rerun.
* **Prediction** retains invalid windows with the label ``Not_scored``.
  Count these rows separately when summarizing predictions.

Use the supplied model
-------------------------

Run from the installation directory. Set ``predict_table`` to your
input path and ``out`` to a writable directory. Load only trusted models.

.. code-block:: bash

   model="$PWD/snakemake/script/target_prediction/overall_multinomialnb_model.pkl"
   mkdir -p "$out"
   python script/python/PUSscan_predict.py -model_file "$model" \
       -to_predict "$predict_table" -output_dir "$out"

Read ``overall_multinomialnb_model_prediction.txt``. Interpret the class
and probability columns together and check the number of unscored rows.
The packaged model preserves the learned vocabulary and probabilities
and was serialized with scikit-learn 1.10.0.

Train a model with your own labels
-------------------------------------

Include at least two classes with at least two observations each.
Use a separate prediction table for the sites of interest. Set
``training_table``, ``predict_table`` and ``out`` to your own paths.

.. code-block:: bash

   python script/python/PUSscan_build.py -training_file "$training_table" \
       -model_name trial -to_predict "$predict_table" -output_dir "$out"

PUSscan splits rows 80/20 with seed 42 before fitting the 4-mer vocabulary.
Only the training split is fitted. Keep ``trial_multinomialnb_model.pkl``,
``trial_model_metadata.json`` and ``trial_heldout.tsv`` together. Review
the held-out predictions separately from ``trial_model_prediction.txt``.
The held-out file contains sequences, so protect it like the source data.
