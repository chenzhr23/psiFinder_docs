.. _sites-distribution:

MetaGene distribution
========================

.. raw:: html

   <span id="input"></span>

Open **Tools → MetaGene** to summarize where candidate sites fall along
transcripts. Provide a stranded site BED, matching genome FASTA, GTF
and feature annotation BED6. The GTF defines transcripts. The BED6
provides feature annotations.

.. image:: /images/MetaGene.png
   :align: center
   :alt: MetaGene inputs and transcript selection mode

Select transcripts
---------------------

**Recommended** selects one eligible transcript for each chromosome,
1-based site coordinate, strand and gene ID. It ranks by total spliced
exon length including UTRs, then takes the first transcript ID in byte
order. Two overlapping genes can each contribute a record.

**Paper reproduction** retains the first candidate per coordinate in
annotation order and applies the original filter across the selected
transcript IDs. This can retain additional rows. An older saved form
without a mode opens with this setting.

.. code-block:: bash

   bash script/shell/metagene.sh -i "$sites" -g "$genome" -a "$gtf" \
       -A "$annotation_bed6" -M recommended

Use ``-M historical`` for the earlier rules. Quick Start forwards its
``analysis_mode`` setting to the distribution step.

.. _metagene-output:

Inspect the distribution
---------------------------

For a standalone run, read the absolute directory printed after
``metagene result in``. The files are beside the input BED, even if you
supplied a relative path. For example, ``"my run/sites.bed"`` produces
``sites_metagene_pseudoU_standard.pdf`` in ``my run/``. Quote paths
containing spaces when running from a terminal.

For :doc:`Quick Start <snakemake pipline>`, look under
``snakemake/output/sites_annotation/`` in the job directory and open your
comparison folder. For :ref:`findMotif profiles <motif-mrna>`, look in the
motif output directory.

* ``*_metagene.txt`` contains intermediate annotations. Recommended mode
  adds ``strand``, ``gene_id``, ``transcript_length`` and ``feature``.
* ``*_pseudoU.dist.uniq.txt`` records the retained distances.
* ``*_metagene_pseudoU_standard.pdf`` and
  ``*_metagene_pseudoU_norm_length.pdf`` show the distribution views.

Regenerate from BED and GTF when possible. With only a legacy distance
table the R tools use gene name and an unspecified strand as a fallback.

.. _transcript-lock:

When START is disabled
-------------------------

After submission, **START** remains disabled until the job and its
result dialog close. MetaGene and :doc:`CodonPre <Ψ-sites Codon Preference>`
share intermediates beside the BED. Only one job can write to a given
prefix at a time, including from a terminal or another window.

If a second job reports an active writer, wait for the first to finish
or use a different copy of the BED with its own prefix. An empty
``.psiFinder-transcript.lock`` file may remain after completion. Its
presence alone does not indicate an active job. Leave the file in
place while a job is running.
