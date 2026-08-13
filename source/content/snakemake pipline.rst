snakemake pipline
===========================



.. role:: red

.. contents::
    :local:

For a quick start of Ψ-sites data analyses, we developed a snakemake pipline and designed corresponding QT widget for easy running.

.. image:: /images/Quick_start.png
   :align: center

Input
------

Select Genome
**************
Current version of psiFinder snakemake pipline mainly support :red:`Group: Mammal->Genome: Homo_sapiens->Assembly: hg38`, more support for other species will coming soon.


Data upload
**************
Users should ``browse`` and locate ``fastq|fasta fastq.gz/fasta.gz fq/fa fq.gz/fa.gz`` file for both CMC-input and CMC-treated samples.

-  If ``Barcode removal`` is checked, it will enable 5'/3' barcode setting, remove ``LENGTH`` (`cutadapt <https://cutadapt.readthedocs.io/en/stable/guide.html>`_) bases from reads.
-  If ``Adapter removal`` is checked, it will enable 5'/3' adapter setting, sequence of an adapter ligated to the 5'/3' end will be cutadapt.

Library layout
**************
The panel handles both single-end and paired-end libraries, and the choice is stored in
the configuration as :red:`library_layout`.

-  ``single``: each sample is one read file, staged to ``snakemake/reads/input/<sample>.fastq``
   and ``snakemake/reads/treat/<sample>.fastq``.
-  ``paired``: both mates are staged to ``snakemake/reads/input_pe/<sample>_R1.fastq`` and
   ``<sample>_R2.fastq`` (likewise ``treat_pe``). The workflow then trims both mates with
   cutadapt, merges the overlapping pairs with `FLASH <https://ccb.jhu.edu/software/FLASH/>`_
   and collapses the merged reads, which produces the same
   ``snakemake/reads/{input,treat}/<sample>.fastq`` the single-end path uses. Everything
   downstream is shared between the two layouts.

.. note:: In paired-end mode the adapters are already removed while the mates are trimmed,
   so ``Adapter removal`` is switched off automatically for the merged reads. Do not add the
   barcodes a second time. The merge behaviour is tuned by the ``flash_min_overlap``,
   ``flash_max_overlap`` and ``flash_mismatch`` keys, and read collapsing by
   ``collapse_reads``.

Basic analyses
**************
Current version of psiFinder snakemake pipline provides four basic analysis module of Ψ-sites:
(1) identification; (2) annotation; (3) distribution; (4) target prediction. The target
prediction module runs both branches in one pass: ``psiACAscan`` for snoRNA-guided sites and
``PUSscan`` for PUS-dependent sites, so the workflow only finishes once both
``..._fa.out`` and ``overall_multinomialnb_model_prediction.txt`` are written.

Mode options
**************
Different mode options are provided for selection on SVM/ANN/User-defined approaches.

Filter threshold
***********************
If User-defined ``Mode options`` is checked, then ``Filter thresholds`` is enable to customize the threshold of the six key metrics.

.. note:: All user input is recorded as a YAML file. Running the panel writes two
   copies: ``config/<input>_versus_<treat>_quickstart_config.yml`` as a record, and
   ``quickstart_config.yml`` in the installation root, which is the file the
   Snakefile actually reads. The record copy lets users reload a previous
   configuration by simply clicking the ``CONFIG`` button.

Results appear under ``snakemake/output/``, in subdirectories named after the
analysis type and the ``<input>_versus_<treat>`` comparison.

.. tip:: The same workflow can be driven entirely from a terminal, which is the
   only option on a server without a display. See
   :doc:`Installation` for the ``quickstart_config.yml`` key order, the
   ``cp_unzip.sh`` / ``cp_unzip_pe.sh`` read preparation and the ``psiFinder.sh``
   invocation, including the ``-l single|paired`` flag.
