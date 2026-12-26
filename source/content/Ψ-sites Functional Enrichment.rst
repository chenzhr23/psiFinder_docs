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
dependency check sends no genes. Use a separate, writable Linux directory
that supports hard links for each job. Keep species, engines and batches
separate. Wait for an active job to finish. If an interrupted job leaves
a lock, start the next analysis in a fresh directory.

.. _enrichment-engines:

Choose the enrichment method
-------------------------------

**g:Profiler** is the default. Leave **KEGG only** unchecked. The request
sends the set name, organism and unique identifiers to g:Profiler over
HTTPS. Quantitative values remain local. KEGG diagram requests use
pathway IDs. Submit only data you may share with the service.

**KEGG only (online, BH)** (:kbd:`Alt+K`) retrieves the pathway catalogue
and gene links from KEGG and calculates enrichment locally. Only species
or pathway identifiers go to KEGG. Set names, gene lists and values stay
local. This method provides no GO or Reactome results. psiFinder never
switches methods automatically. Record the engine, database release
when available, correction and query date.

Choose **hsapiens** for human or **mmusculus** for mouse. For colouring,
use exact gene symbols for the selected species, Entrez Gene IDs or
unversioned Ensembl gene IDs. Use finite numeric values and one entry
per line, without a header.

Try a human gene set
-----------------------

.. raw:: html

   <span id="input"></span>

#. For the default example, leave **KEGG only** unchecked.
   Select **hsapiens** and enter ``Guide`` as the set name.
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
Use one organism per job. Online results can change as databases are
updated. Read the status table for the current run.

Run a separate KEGG-only analysis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use a second directory even for the same example. Keep the g:Profiler
outputs for comparison.

.. code-block:: bash

   cd "$HOME/.local/opt/psiFinder"
   kegg_out=$(mktemp -d "$HOME/pseUfun-KEGG.XXXXXXXX")
   printf '%s\n' "$kegg_out"
   cp "$HOME/Downloads/Guide.txt" "$kegg_out/Guide.txt"
   Rscript script/r/pseUfun.r -s hsapiens -f Guide.txt -o "$kegg_out" --engine kegg
   cat "$kegg_out/Guide_pseUfun_status.csv"

The background is the set of unique genes linked to at least one KEGG
pathway for the species. Check ``*_KEGG_ORA_ids.csv`` for exclusions.
The test uses exact, unique Entrez mappings in that background and the
upper tail of the hypergeometric distribution. Benjamini–Hochberg
correction covers all linked pathways for each set, including zero hits.

* ``*_KEGG_ORA_all.csv`` lists all tested pathways. ``raw_p`` is unadjusted
  and ``p_value`` contains the adjusted value.
* ``*_KEGG_ORA.csv`` lists pathways with adjusted P ≤ 0.05.
* ``*_KEGG_ORA_sources.csv`` records source URLs, timestamps, versions and hashes.

Read the output
------------------

For the default method, g:Profiler uses the annotated background and g:SCS correction with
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
``engine``, ``correction``, ``terms``, ``pathways``, ``state`` and ``detail``. The overall log can say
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

If enrichment succeeded but KEGG could not supply a diagram, keep the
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

For a KEGG-only run use the original KEGG output directory and include
the engine explicitly.

.. code-block:: bash

   Rscript script/r/pseUfun.r -s hsapiens -f Guide.txt -o "$kegg_out" --engine kegg --resume-pathways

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
a longer pause. A failed statistical request is recorded as ``FAILED``. Check access to
``biit.cs.ut.ee`` for g:Profiler, along with the proxy, system clock and
CA certificates. For persistent outages or long rate limits, wait until the
service is available. Correct certificate errors without turning off HTTPS
verification. If the statistical request failed, use a fresh
output directory and rerun the affected set.
