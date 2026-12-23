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

Open :menuselection:`Tools --> Quick start`. To reuse a saved YAML file,
click **CONFIG** and check the loaded paths, sample names and analysis
mode. For a new configuration, follow the steps below.

#. Choose **Mammal**, **Homo_sapiens** and **hg38**. Browse to the two files.
   Use short distinct sample names such as ``A1`` and ``A2``.
#. Enable barcode removal only for ends with a barcode. Enter base counts
   for barcodes and sequences for adapters. Skip trimming already performed.
#. Select the steps you need. Choose :doc:`the analysis mode <Analysis modes>` before changing
   thresholds. **Ψ-sites Distribution** runs MetaGene. **Ψ-sites Targets** runs both
   psiACAscan and PUSscan.
#. For annotation, distribution or target prediction, select exactly one
   of **SVM**, **ANN** or **User-defined**. Only User-defined uses the six
   filter thresholds in this panel.
#. Click **START** once to submit the job.

.. image:: /images/Quick_start.png
   :align: center
   :alt: Quick Start with one input file, one treated file and the analysis mode selector

.. _quick-submit:

Submit one job at a time
~~~~~~~~~~~~~~~~~~~~~~~~~~

In Figshare v8, **START** stays disabled in the submitting window while
psiFinder checks the inputs, runs Snakemake and displays the results.
Rapid clicks during this time do not queue another run. Close the result
windows and dismiss the final message before submitting another job.

If a check fails, dismiss the message and correct the inputs in the same
window. For example, choose two different files if both fields point to
the same reads. Check the required fields if **START** remains disabled.
A new submission creates a new run directory.

.. _quick-previews:

Review the result windows
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When **Ψ-sites Annotation** and **Ψ-sites Targets** are selected and sites
are annotated, the results appear in the order below. Click **Close** in
each window to see the next result. Check the comparison in the title,
for example ``A1_versus_A2``, before copying a path.

* :doc:`psiAnnotator <Ψ-sites Annotation>` shows ``*_anno_stopRatioFC.txt``.
* :doc:`psiACAscan <Ψ-sites snoRNA Target Prediction>` shows ``*_pseudoU.txt``.
  If the scan finds no snoRNA pairs, acknowledge the message to continue
  to PUSscan.
* :doc:`PUSscan <Ψ-sites PUS Target Prediction>` shows the enzyme predictions
  in ``overall_multinomialnb_model_prediction.txt``.

The read-only preview fits the available desktop and initially shows up
to 200 lines including the header. Scroll sideways for more columns.
Scrolling near the bottom loads the next 200 lines. To open the full
table, click the path beside **Close**, press :kbd:`Ctrl+A` and
:kbd:`Ctrl+C`, then paste the path into your file manager. Closing a
preview leaves the output on disk.

.. figure:: /images/Quick_start_PUSscan.png
   :align: center
   :alt: PUSscan result window with two scrollbars, a selectable file path and a Close button

   PUSscan on a 640 × 480 desktop. The horizontal scrollbar reveals
   columns beyond the right edge of the table.

Use the **Run directory** link in the completion message to locate the
files for this comparison. Record the path before closing the message.
If no sites were annotated, see :ref:`quick-empty`.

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

When the desktop reports **Quick Start completed with 0 annotated sites.**,
use **Run directory** to inspect the output. This single message replaces
the empty annotation, snoRNA and PUS previews.

.. figure:: /images/Quick_start_no_sites.png
   :align: center
   :alt: Quick Start reports zero annotated sites and links to the run directory

   A completed run with no annotated sites. The link opens this run's folder.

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
