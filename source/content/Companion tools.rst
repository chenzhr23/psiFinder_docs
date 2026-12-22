Tracks, overlaps and file viewers
====================================

Open **Tools** with **Alt+T** to reach these commands, including on a
small screen. For command-line examples, activate the dedicated analysis
environment and work from the installation directory.

.. _tracks-region:

rtsTracks
------------

Choose a plot based on the files you already have. For a region and BAMs,
provide the same assembly for the region, FASTA, treatment BAM and input
BAM. The script looks for a matching BED12 beside the FASTA, such as
``sample.fa`` and ``sample.bed12``. For ``hg38.fa`` it can use the bundled
human BED12. Confirm the assembly yourself even if coordinates are valid.

.. image:: /images/rtsTracks.png
   :align: center
   :alt: Inputs for plotting reverse-transcription stops and read coverage

For a BAM-based plot, provide **one region per BED file**. Use tabs
between fields, a zero-based start, an exclusive end greater than the
start, and ``+`` or ``-`` in column 6. The region check ignores blank lines
and lines beginning with ``#``. A file with zero or multiple regions, or
an invalid interval or strand, exits with code 2 before BAM processing
or replacement of existing tracks.

For several regions, run each separately with a distinct output prefix.
The example below writes one BED6 interval to ``region.bed``. Set ``out``
to a new directory and set ``genome``, ``treated_bam`` and ``control_bam``
to matching hg38 files. Choose the highlight in the last argument to
match your region.

.. code-block:: bash

   mkdir -p "$out"
   region_bed="$out/region.bed"
   printf 'chr21\t8209631\t8211499\t18S\t0\t+\n' > "$region_bed"
   bash script/shell/stoprate_plot_psiFinder.sh \
       "$region_bed" "$genome" "$treated_bam" "$control_bam" "$out/track" 33

When plotting precomputed site measurements, use a 39-column psiFinder
evidence BED, optionally with a final label. A BED6 feature reference
alone lacks the read counts and stop metrics. The absolute-coordinate
example below shows the argument order for a region on chromosome 21.

.. code-block:: bash

   bash script/shell/stoprate_plot_abs.sh chr21 8209631 8211499 + \
       "$sites" "$out" region 8209749

Venn diagram
---------------

Use one identifier per line without a header. Choose one definition
for every set, for example ``*_uniq_chrloc.txt`` for locus-based keys
or ``*_uniq_seq.txt`` for sequences. Mixing definitions changes what
an overlap means.

.. image:: /images/Venn.png
   :align: center
   :alt: Venn diagram input lists and output settings

.. code-block:: bash

   bash script/shell/venn_plot_wrap.sh -o "$out/comparison" -- \
       -a "$list1" -b "$list2" -c "$list3" -o "$out/comparison"

Check the ``_overlap.pdf`` plot against the ``_venn.txt`` and
``_venn_overlap.txt`` tables.

Inspect files and reload settings
------------------------------------

* **Find adaptor** helps inspect candidate adapter sequences before
  :doc:`Quality Control`. Confirm the appropriate sequence and read end
  against your library design.
* **View bed** opens text files for inspection. Preserve the original
  tabs and evidence fields when making a copy.
* **View svg** previews vector graphics. Keep the original file when
  exporting a raster copy.
* **CONFIG** reloads a module's saved settings. Analysis forms store
  versioned UTF-8 JSON in ``.txt`` files under ``config/``. Clear up any
  ambiguous paths in older forms by re-entering them. Quick Start uses
  YAML in the run directory.
