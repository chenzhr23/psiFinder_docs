.. _sites-functional-enrichment:

Online enrichment with pseUfun
=================================

Use **Tools → pseUfun** to test a gene set for enriched terms.
A one-column list produces enrichment statistics and plots.
A second numeric column also requests KEGG pathway colouring where possible.
**Values affect the colours only.** The significance test uses the gene list.

.. contents:: On this page
   :local:
   :depth: 1

Before submitting
--------------------

Complete :ref:`online-setup` with the analysis environment active. The
dependency check does not send a query. The actual analysis sends the
set name, organism and unique gene identifiers to g:Profiler over HTTPS.
Numeric values remain local. The application requests pathway files
from KEGG using pathway IDs. Only submit data you can share with these
services.

Choose **hsapiens** for human or **mmusculus** for mouse. For colouring,
use exact gene symbols for the selected species, Entrez Gene IDs or
unversioned Ensembl gene IDs. Use finite numeric values and one entry
per line, without a header.

Try a human gene set
-----------------------

.. raw:: html

   <span id="input"></span>

#. Select **hsapiens** and enter ``Guide`` as the set name.
#. Paste the eight illustrative rows below. The values are examples,
   not experimental measurements.
#. Select a **new writable output directory**. To add another set, use
   **ADD** and give each set a unique name. Avoid surrounding spaces,
   leading hyphens, slashes, commas and line breaks in names.
#. Click **START**. Check the status table even if the command completed.

.. literalinclude:: /examples/Guide.txt
   :language: text
   :caption: Guide.txt

.. image:: /images/pseUfun.png
   :align: center
   :alt: Human quantitative gene set and output directory in pseUfun

Run from a terminal
~~~~~~~~~~~~~~~~~~~~~~

:download:`Save Guide.txt </examples/Guide.txt>` to your Downloads
directory. Run the following from a terminal with the analysis environment
active. The example creates a new directory and prints its location.
The ``-f`` argument contains the filename inside that directory.

.. code-block:: bash

   cd "$HOME/.local/opt/psiFinder"
   out=$(mktemp -d "$HOME/pseUfun.XXXXXXXX")
   printf '%s\n' "$out"
   cp "$HOME/Downloads/Guide.txt" "$out/Guide.txt"
   Rscript script/r/pseUfun.r -s hsapiens -f Guide.txt -o "$out"
   cat "$out/Guide_pseUfun_status.csv"

For multiple sets, place each text file in the new directory and give
the filenames in order, for example ``-f Guide.txt,Splice.txt``.
Use one organism per job. In a validation run with the eight rows above,
the human query returned 123 significant terms and two diagrams,
``hsa03010`` and ``hsa05171``. Service and annotation updates can change
the counts. Use the current status table to judge completion.

Read the output
------------------

g:Profiler uses the annotated background and g:SCS correction with
a 0.05 threshold. Start with ``*_gprofiler.csv``. Compare the term ID,
source, corrected P value and intersection with the submitted list.
GO and Reactome panels appear only for significant terms from those sources.

For quantitative input, pseUfun considers up to ten significant KEGG
terms per set. Use these files to check the colouring.

* ``*_KEGG_mapping.csv`` records how each identifier mapped. Identical
  duplicate rows collapse. Conflicting values, ambiguous matches, missing
  matches and non-unique Entrez mappings are excluded from colouring.
* ``*_KEGG_values.csv`` records the values supplied to individual pathways
  and whether each diagram was rendered.
* ``*_pathview.pdf`` contains successfully rendered diagrams. A multi-set
  job also produces a combined report in input order. If no pathway
  can be drawn, there is no pathway PDF.

Check each set before interpreting a result
----------------------------------------------

Open ``*_pseUfun_status.csv``. Read the row for **each group** and compare
``terms``, ``pathways``, ``state`` and ``detail``. The overall log can say
``PARTIAL`` even when the program exits successfully.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Per-set state
     - Interpretation and next step
   * - ``OK``
     - Requested outputs completed.
   * - ``NOT_REQUESTED``
     - One-column list. Enrichment ran without quantitative colouring.
   * - ``NO_RESULTS``
     - No significant terms. Check organism and identifiers. No plots are expected.
   * - ``NO_KEGG``
     - No significant KEGG terms. Other sources can still have results.
   * - ``EXCLUDED_IDS``
     - Review the mapping table for excluded identifiers before interpreting colour.
   * - ``SKIPPED_PATHWAYS``
     - Read the affected IDs and reasons. Retry only when a download or rendering checkpoint exists.
   * - ``MISSING_DEPENDENCY``
     - Repair the online environment, check it and repeat the analysis in a fresh directory.
   * - ``FAILED``
     - Check the error. If statistical results are missing, rerun the affected set in a new directory.

Recover missing KEGG diagrams
--------------------------------

If g:Profiler succeeded but KEGG could not supply a diagram, keep the
output directory intact. The dialog lists the missing pathway IDs.
Restore connectivity and select **Retry** to fetch only those diagrams.
The saved statistics are reused and the genes are not submitted again.

.. image:: /images/pseUfun_retry.png
   :align: center
   :alt: Partial results dialog listing two missing KEGG IDs with Retry and Close actions

After closing the dialog, you can also resume from a terminal. Use the
**original** ``out`` path from the first run, not a newly created directory.
Keep the same species, filenames, input order and contents.

.. code-block:: bash

   cd "$HOME/.local/opt/psiFinder"
   Rscript script/r/pseUfun.r -s hsapiens -f Guide.txt -o "$out" --resume-pathways
   cat "$out/Guide_pseUfun_status.csv"

The retry checks input and result fingerprints in ``*_pseUfun_retry.json``,
retains previously rendered diagrams and rebuilds the affected PDFs in
order. The checkpoint disappears after all pending diagrams are recovered.
If inputs or saved outputs changed, start a new analysis. Retrying cannot
resolve a missing gene mapping.

Connection failures
~~~~~~~~~~~~~~~~~~~~~~

Transient connection failures, incomplete responses and HTTP 408, 425,
429, 500, 502, 503 or 504 can trigger up to four retries after the first
attempt. The usual waits are 2, 5, 12 and 25 seconds. A server can request
a longer pause. For persistent outages or long rate limits, wait until the
service is available. Correct certificate errors without turning off HTTPS
verification. If the statistical request failed, use a fresh
output directory and rerun the affected set.
