.. _sites-codon-preference:

Codon preference with CodonPre
=================================

.. raw:: html

   <span id="input"></span>

Open **Tools → CodonPre**. Use a candidate BED with genomic strand, a
genome FASTA, a transcript GTF and a feature annotation BED6 for the
same assembly. Select the mode before running.

.. image:: /images/CodonPre.png
   :align: center
   :alt: CodonPre inputs and transcript selection mode

Run and interpret the analysis
---------------------------------

.. code-block:: bash

   bash script/shell/codon_preference.sh -i "$sites" -g "$genome" \
       -a "$gtf" -A "$annotation_bed6" -M recommended

**Recommended** uses the same :doc:`transcript selection <Ψ-sites Distribution>`
as MetaGene. It follows the selected transcript's coding frame in transcript
direction, including codons split across exon boundaries. A site in a UTR
is not reassigned to a coding region on another isoform. Check the log for
incomplete codons or codons without a usable frame.

**Paper reproduction** (``-M historical``) uses the first candidate in
annotation order, the original mRNA offset and a contiguous codon window.
These rules can change the codon or position assigned to the same locus.

Supply a complete annotation so that the coding frame can be followed
across exons. CodonPre shares :ref:`GTF preparation and temporary storage
requirements <transcript-resources>` with MetaGene. In Paper reproduction
mode, allow enough memory for the largest selected chromosome.

Check the denominators
-------------------------

The site table ``*_codon_preference_bed.txt`` records positions **1, 2
or 3** in the codon. The summary ``*_codon_preference.txt`` and the
plot ``*_codon_preference.pdf`` include only codon–position groups
observed more than once. A site can therefore appear in the site table
without contributing to the summary.

Close the result dialog to re-enable **START**. Use separate BED prefixes
when comparing modes or running MetaGene in parallel. See
:ref:`transcript-lock` for the shared-output protection.
