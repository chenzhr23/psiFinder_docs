.. _snakemake-pipline:

Quick Start with Snakemake
=============================

Use **Quick start** for a control and treated library from **human hg38**.
For a different assembly, do not relabel the reads as hg38. The bundled
site, rRNA and snoRNA resources are specific to that assembly.

.. contents:: On this page
   :local:
   :depth: 1

.. _select-genome:
.. _data-upload:
.. _library-layout:

Prepare two input files
--------------------------

.. raw:: html

   <span id="input"></span>

Finish :doc:`Installation`, including reference data and the local check.
Quick Start takes **one file for each condition**. It accepts ``.fastq``,
``.fq``, ``.fasta`` and ``.fa``, optionally gzipped. Both files must exist
and refer to different data. FASTA placeholder quality scores are never trimmed.

.. important::

   The two fields represent **input** and **treat**. Each corresponds to a condition. For paired
   libraries, :doc:`trim the pairs <Quality Control>` and prepare a suitable
   single read stream for each condition according to the library protocol.
   This version of Quick Start does not take four mate files or a
   ``library_layout: paired`` switch.

.. _basic-analyses:
.. _mode-options:
.. _filter-threshold:

Run from the desktop
-----------------------

#. Choose **Mammal**, **Homo_sapiens** and **hg38**. Browse to the two files.
   Use short distinct sample names such as ``A1`` and ``A2``.
#. Enable barcode removal only for ends with a barcode. Enter base counts
   for barcodes and sequences for adapters. Skip trimming already performed.
#. Select the steps you need. Choose :doc:`the analysis mode <Analysis modes>` before changing
   thresholds. **Distribution** runs MetaGene. **Targets** runs both
   psiACAscan and PUSscan.
#. For annotation, distribution or target prediction, select exactly one
   of **SVM**, **ANN** or **User-defined**. Only User-defined uses the six
   filter thresholds in this panel.
#. Click **START** once. Keep the run directory shown in the completion
   message. Use **CONFIG** to load an earlier YAML file.

.. image:: /images/Quick_start.png
   :align: center
   :alt: Quick Start with one input file, one treated file and the analysis mode selector

Run from a terminal
----------------------

:download:`Download quickstart_config.yml </examples/quickstart_config.yml>`
and put it in the installation directory. Set ``se_input`` and ``se_treat`` to
your actual files. Relative paths resolve from the YAML directory.
The example requests SVM, annotation and target prediction.

.. literalinclude:: /examples/quickstart_config.yml
   :language: yaml
   :caption: quickstart_config.yml

From the active analysis environment, inspect the normalized configuration
without launching Snakemake, then start one job.

.. code-block:: bash

   cd "$HOME/.local/opt/psiFinder"
   bash snakemake/psiFinder.sh -c quickstart_config.yml --show
   bash snakemake/psiFinder.sh -i A1 -t A2 -c quickstart_config.yml

``-i`` and ``-t`` are sample prefixes. Match the YAML exactly. Use letters,
digits, underscores, dots or hyphens. Avoid a leading hyphen, the reserved
separator ``_versus_`` and the names ``.`` and ``..``.
A legacy YAML file without ``analysis_mode`` selects historical behaviour.

For a long unattended job, use a terminal multiplexer or submit the command
through your scheduler. The older ``cp_unzip.sh`` wrapper already launches a
workflow. Running it as a preparation step would duplicate the analysis.

Find and verify the results
------------------------------

Each invocation creates a separate ``runs/quick-*/`` directory. Record the
exact directory for your job, particularly if several are running.

* ``source.yml`` contains the submitted configuration. ``quickstart_config.yml``
  records the resolved configuration for replay. The GUI also writes ``request.yml``.
* ``manifest.json`` records input paths, sizes, SHA-256 hashes, state and
  targets. Check for ``complete`` and inspect ``quickstart.log`` on failure.
* ``snakemake/output/`` **inside the run directory** contains the requested
  analyses by step and comparison. For example, look under
  ``sites_annotation/A1_versus_A2/`` for annotation.
* In ``sites_target_prediction/A1_versus_A2/``, inspect ``*_fa.out``,
  ``*_pseudoU_high_confidence.txt``, ``*_pair_counts.tsv`` and
  ``overall_multinomialnb_model_prediction.txt``. A completed scan can
  legitimately report zero snoRNA interactions.

Keep the original reads accessible when rerunning a saved configuration.
Use :doc:`Ψ-sites and snoRNA Interaction` for individual duplexes or
:doc:`Ψ-sites Annotation` to trace the retained loci.

.. _quick-empty:

A completed run with no annotated sites
-------------------------------------------

In the run directory, open ``manifest.json``. If ``state`` is ``complete`` and
``annotation_status`` is ``NO_RESULTS``, the workflow finished with no
annotated sites. Check the :ref:`model-specific prediction and annotation
tables <empty-annotation>` before changing any thresholds.

For example, an SVM run can score many sites and call none positive.
Compare the total and positive BEDs under ``snakemake/output/svm/``.
The annotation tables keep their headers. If requested, target prediction
produces empty results without inferring targets, and the MetaGene PDF
explains why the distribution was skipped. A failed job or a missing
required output needs investigation in ``quickstart.log``.

For a model with tied cross-validation errors, see
:ref:`how to read the SVM tuning plot <svm-tuning>`.

.. _star-preflight-log:

If the STAR index build stops before alignment
------------------------------------------------

Open the directory printed for this run, then check both logs.

* ``quickstart.log`` records the workflow and the reason the job stopped.
* ``snakemake/logs/star/star_index_hg38.log`` records the resource check
  even if it stops the job before STAR starts. When the check only
  issues a warning, STAR appends its output to the same log.

For a new full hg38 index, plan for at least **40 GB of RAM** and
**50 GB of free disk space**. The check stops the build if either
the detected memory limit or available disk space is below 28 GB.
Check the memory available to WSL or your scheduled job and the
free space on the index volume. Increase the limiting resource and
rerun Quick Start. A compatible existing :doc:`STAR index <Transcripts Alignment>`
skips the build check.

Use ``PSIFINDER_STAR_PREFLIGHT=warn`` only if you have verified that
the reported limit is inaccurate. This makes the check advisory and
does not increase the resources available to STAR.
