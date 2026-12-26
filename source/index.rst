.. _all-in-one-solution-for-pseudouridylation-data-analyses:

psiFinder
============

Identify candidate pseudouridine (Ψ) sites from reverse-transcription stops
in control and treated RNA libraries. Use the desktop interface for individual
analyses or run the human hg38 workflow from a terminal.

**psiFinder v1.0.0 · Linux x86_64** · `Download psiFinder <https://ndownloader.figshare.com/files/73037485>`_ ·
`SHA256SUMS.txt <https://ndownloader.figshare.com/files/73037482>`_ ·
`Figshare v9 <https://doi.org/10.6084/m9.figshare.30129355.v9>`_ · :ref:`Release notes <release-notes>`

**In v1.0.0** · :ref:`Check your version <product-version>`,
:ref:`choose a STAR index for hg38 <star-modes>`,
:ref:`choose an enrichment method <enrichment-engines>` and
:ref:`interpret rtsTracks coordinates <tracks-region>`.

.. container:: pathways

   **First run**

   :ref:`Verify the download <verify-archive>`, :doc:`install psiFinder <content/Installation>`
   and check your environment. Follow :doc:`Quick Start <content/snakemake pipline>`
   with your own read files.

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

A predicted modification or interaction is a candidate for follow-up.
Keep the supporting reads, analysis mode and input identifiers with your results.
