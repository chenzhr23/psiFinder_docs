.. _all-in-one-solution-for-pseudouridylation-data-analyses:

psiFinder
============

Identify candidate pseudouridine (Ψ) sites from reverse-transcription stops
in control and treated RNA libraries. Use the desktop interface for individual
analyses or run the human hg38 workflow from a terminal.

.. container:: pathways

   **First run**

   :doc:`Install psiFinder <content/Installation>`, check your environment,
   then run :doc:`Quick Start <content/snakemake pipline>` with your own read files.

   **Reanalyse a dataset**

   :doc:`Choose an analysis mode <content/Analysis modes>` before setting
   thresholds. Compare sites, representatives and predicted guide–target pairs
   using the corresponding output tables.

   **Explore existing results**

   :doc:`View a snoRNA duplex <content/Ψ-sites and snoRNA Interaction>`,
   :doc:`scan miRNA targets <content/Ψ-sites miRNA Target Prediction>`
   or :doc:`test gene sets online <content/Ψ-sites Functional Enrichment>`.

.. image:: /images/psiFinder.png
   :align: center
   :alt: Desktop workspace with quality control, alignment, site identification and prediction panels

.. _contents:

.. toctree::
   :caption: Getting started
   :maxdepth: 1

   content/Installation
   content/snakemake pipline
   content/Analysis modes

.. toctree::
   :caption: From reads to sites
   :maxdepth: 1

   content/Quality Control
   content/Transcripts Alignment
   content/Ψ-sites Identification
   content/Ψ-sites Annotation
   content/Ψ-sites Distribution
   content/Ψ-sites Codon Preference
   content/Ψ-sites Differential Modification

.. toctree::
   :caption: Predictions and interpretation
   :maxdepth: 1

   content/Ψ-sites snoRNA Target Prediction
   content/Ψ-sites and snoRNA Interaction
   content/Ψ-sites PUS Target Prediction
   content/Ψ-sites miRNA Target Prediction
   content/Ψ-sites Motif Searching
   content/Ψ-sites Functional Enrichment
   content/Companion tools

.. toctree::
   :caption: Further information
   :maxdepth: 1

   content/RpsiFinder R package
   content/About psiFinder

The :ref:`release fingerprint <release-files>` identifies the Linux build covered
here. A predicted modification or interaction is a candidate for follow-up.
Keep the supporting reads, analysis mode and input identifiers with your results.
