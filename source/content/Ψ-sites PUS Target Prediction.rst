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

Prepare a sequence table
---------------------------

.. raw:: html

   <span id="input"></span>

Use a tab-delimited annotation TXT with ``extendSeq_20nt`` or a table
with a ``Y_extendSeq_20nt`` column. Supply a 41-base sequence with T, U
or Y at position **21**. Retain one row per example and keep the
identifier columns needed to join results back to sites. Invalid
windows are retained in the prediction table with ``Not_scored``.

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

Add a ``class`` column to the training table. Use a separate prediction
table for the sites of interest.

.. code-block:: bash

   python script/python/PUSscan_build.py -training_file "$training_table" \
       -model_name trial -to_predict "$predict_table" -output_dir "$out"

PUSscan splits rows 80/20 with seed 42 before fitting the 4-mer vocabulary.
Only the training split is fitted. Keep ``trial_multinomialnb_model.pkl``,
``trial_model_metadata.json`` and ``trial_heldout.tsv`` together. Review
the held-out predictions separately from ``trial_model_prediction.txt``.
The held-out file contains sequences, so protect it like the source data.
