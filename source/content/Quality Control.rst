.. _quality-control:

Read quality control
=======================

.. raw:: html

   <span id="input"></span>

The **Quality Control-SE** and **Quality Control-PE** panels run Cutadapt.
Choose control and treated files with distinct sample stems. Supported
extensions are ``.fq``, ``.fastq``, ``.fq.gz`` and ``.fastq.gz``. Compressed
and uncompressed files may be mixed when their extensions match the data.

Single-end reads
-------------------

Provide one file for the control and one for the treatment. Set barcode
lengths and adapter sequences separately at each end as needed. The example
uses a minimum read length of 20, a minimum adapter overlap of 3 and
quality cutoffs of 15. Set these values for your experiment.

.. code-block:: bash

   bash script/shell/1_QC_SE.sh -a "$control" -b "$treated" \
       -k 2 -l 3 -m 20 -n 0.1 -p 15 -q 15 -o "$out"

Look for ``<sample>.cutadapt.*`` and ``<sample>_statistics.txt``.
Check retained reads and lengths in the report before alignment.

.. image:: /images/QC_SE.png
   :align: center
   :alt: Control and treated single-end reads with separate trimming settings

Paired-end reads
-------------------

Supply four FASTQ files. Lowercase ``-a`` and ``-b`` identify the first mates
of control and treatment. Uppercase ``-A`` and ``-B`` supply the corresponding
second mates. Keep the pair order synchronized.

.. code-block:: bash

   bash script/shell/1_QC_PE.sh \
       -a "$control_R1" -A "$control_R2" -b "$treated_R1" -B "$treated_R2" \
       -k 2 -l 3 -m 20 -n 0.1 -p 15 -q 15 -o "$out/R1" -O "$out/R2"

Check both ``*.read1.cutadapt.*`` and ``*.read2.cutadapt.*`` outputs.
The paired Cutadapt report is written under the first output directory.
Use ``bash script/shell/1_QC_PE.sh --help`` for the end-specific barcode
and adapter arguments.

.. image:: /images/QC_PE.png
   :align: center
   :alt: Paired-end quality control with control and treatment mates

.. _merge-paired-end-reads:
.. _collapse-duplicated-reads:

Continue to alignment
------------------------

Trimming produces paired read files. The supplied
:doc:`alignment form <Transcripts Alignment>` and :doc:`snakemake pipline`
each take a single read stream per condition. Prepare those streams using
the orientation and RT-stop end defined by your protocol. Do not use mates
as conditions or concatenate them into a single library by default.
