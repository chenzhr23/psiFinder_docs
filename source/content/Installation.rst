Installation
===============

The desktop application runs on **Linux x86_64**, including WSL2 with a
working display. For a compute server without a display, use the
:doc:`command-line workflow <snakemake pipline>`. Opening the window checks
the interface only. Analysis also requires the tools in the Conda environment.

.. contents:: On this page
   :local:
   :depth: 1

.. _release-files:

psiFinder download
---------------------

Download both files from `Figshare v8 <https://doi.org/10.6084/m9.figshare.30129355.v8>`_
to a new directory. This archive was published on **23 December 2026**.

* `psiFinder-latest-linux-x86_64.tar.gz <https://figshare.com/ndownloader/files/72935365>`_ (276,884,890 bytes)
* `SHA256SUMS.txt <https://figshare.com/ndownloader/files/72935362>`_ (103 bytes)

For a terminal download on Linux or WSL2, open an empty directory in
your Linux home folder. Use Figshare's direct file URLs with ``curl``.

.. code-block:: bash

   curl -fL --retry 3 -o SHA256SUMS.txt \
       https://ndownloader.figshare.com/files/72935362 &&
   curl -fL --retry 3 -o psiFinder-latest-linux-x86_64.tar.gz \
       https://ndownloader.figshare.com/files/72935365 &&
   sha256sum -c SHA256SUMS.txt

Expect ``psiFinder-latest-linux-x86_64.tar.gz: OK``. If you get an empty
file (for example, HTTP 202 with zero bytes), an HTML page or a checksum
error, stop before unpacking. Open the Figshare v8 record in a browser
and choose **Download file** beside each filename. Restore the exact names
shown above if your browser adds a number. On WSL2, copy both files into
the same Linux directory and :ref:`verify the archive <verify-archive>`.

**Archive SHA-256**

.. code-block:: text

   8ae567208a86a227bd4676e5cedf51303ea83332977c4f6b8cb6e05f80070042

Older builds use the same filename. Check the digest before
:ref:`unpacking <verify-archive>`. Record the Figshare version and digest
alongside your analysis settings.

.. _release-notes:

Release notes for Figshare v8
--------------------------------

**v8** is the version of the `Figshare record <https://doi.org/10.6084/m9.figshare.30129355>`_.
The archive filename still contains ``latest``. Download both v8 files,
verify the checksum and unpack into an empty directory. Keep your old
installation until you have checked your settings and results.

Changes in v8
~~~~~~~~~~~~~~~~

This update changes the desktop interface. The analysis scripts, models
and bundled reference files are unchanged from v7.

#. :ref:`Quick Start <quick-submit>` disables **START** during submission,
   analysis and result review. Rapid clicks in the same window start one
   job. Correct invalid inputs and retry in that window.
#. :ref:`Result previews <quick-previews>` for psiAnnotator, psiACAscan
   and PUSscan fit the available screen. Scroll inside the table and copy
   the file path beside **Close** to open the full result.
#. :ref:`Runs with no annotated sites <quick-empty>` show a single
   completion message with a link to the run directory. For runs with
   results, the enzyme prediction window now carries the **PUSscan** title.

.. _release-notes-for-figshare-v7:

Changes in v7
~~~~~~~~~~~~~~~~

The `v7 archive <https://doi.org/10.6084/m9.figshare.30129355.v7>`_ introduced
the following changes, all retained in v8.

#. :ref:`SVM training <svm-tuning>` saves a tuning table and uses a
   two-dimensional plot if all cross-validation errors are equal.
#. :ref:`Quick Start <quick-empty>` and :ref:`psiAnnotator <empty-annotation>`
   record a successful run with no annotated sites. Empty tables retain
   the column names for the selected model.
#. :ref:`findMotif input <motif-minimum>` requires at least 30 eligible
   sequences. Check the count in ``motif_input.tsv``.
#. :ref:`MetaGene and CodonPre <transcript-resources>` use less memory
   when preparing transcripts from a full annotation.
#. :ref:`HOMER background sampling <motif-seed>` uses seed 42 by default.
   Save the per-region checksums when comparing runs.
#. :ref:`PUSscan training and prediction <pus-windows>` accept the same
   sequence columns and central bases.
#. :ref:`BAM-based rtsTracks <tracks-region>` checks for one valid region
   before processing alignments or replacing output files.

.. _release-notes-for-figshare-v6:

Changes in Figshare v6
~~~~~~~~~~~~~~~~~~~~~~~~~

The `v6 archive <https://doi.org/10.6084/m9.figshare.30129355.v6>`_ introduced
the following changes, all retained in v8.

* :ref:`MIscan settings <miscan-settings>` start at a score of 140,
  energy of −10 kcal/mol and scaling of 4, with strict seed pairing off.
  Review older configurations if the three numeric fields are all zero.
* :ref:`findMotif <motif-mrna>` waits for and verifies both mRNA
  distribution plots for each eligible motif. If plotting fails, the
  motif tables and completed primary figures remain available.
* :ref:`Standalone MetaGene <metagene-output>` prints the absolute
  path to the results beside your input BED, including paths with spaces.
* :ref:`Quick Start <star-preflight-log>` records a failed STAR
  resource check in both the main log and the index log, even when
  STAR cannot start.

.. _release-notes-for-figshare-v5:

Earlier releases
~~~~~~~~~~~~~~~~~~

The `v5 archive <https://doi.org/10.6084/m9.figshare.30129355.v5>`_ remains
available. When reproducing an older analysis, use the archive and
checksum file from the same version.

* :doc:`Analysis modes <Analysis modes>` — use **Recommended** for new
  analyses or **Paper reproduction** for the earlier counting and filtering rules.
* :doc:`SnoTar <Ψ-sites and snoRNA Interaction>` displays the duplex
  and modified score reported by psiACAscan.
* :doc:`MIscan <Ψ-sites miRNA Target Prediction>` reports the genomic strand
  in column 7 and the numeric scan index in column 11. Rerun MIscan if
  an older table has numbers in the strand column.
* :doc:`pseUfun <Ψ-sites Functional Enrichment>` can retry missing KEGG
  diagrams after successful enrichment. Keep the results and retry file
  together to reuse the statistics.

:download:`Download the full installation and usage guide </examples/INSTALL.md>`
for additional launcher flags, mirror settings and repair commands.

Requirements
---------------

* **Host** — Linux x86_64 with glibc 2.34 or newer for the desktop interface.
* **Storage** — about 1.1 GB unpacked, about 6 GB with the hg38 reference
  files. Allow at least 15 GB more for the analysis environment and cache,
  plus space for reads, intermediate files and results.
* **Full hg38 STAR index** — plan for at least 40 GB of RAM and 50 GB of
  additional free disk. An existing compatible index can save a rebuild.
* **Network** — required for downloading dependencies and references.
  Online enrichment also contacts external services.

.. code-block:: bash

   uname -s -m
   ldd --version | sed -n '1p'
   df -h ~

On Ubuntu 24.04, ask an administrator to install the system packages or
run these commands if you have administrative access. Use your regular
account for the rest of the installation. On WSL2, work in your Linux home
directory and check the memory allocated to Linux.

.. code-block:: bash

   sudo apt-get update
   sudo apt-get install -y ca-certificates curl python3 bzip2 xz-utils \
       libsm6 libice6 libx11-6 libxcb1 libgl1 libharfbuzz0b libfontconfig1 \
       libfreetype6 libx11-xcb1 fonts-dejavu-core x11-utils xauth \
       samtools libxml-simple-perl mupdf-tools

.. _verify-archive:

Unpack
---------

Open a terminal in the directory containing both files. The commands below
extract the archive only if verification succeeds. Expect to see
``psiFinder-latest-linux-x86_64.tar.gz: OK``. If the check fails, download
both files again from the same Figshare version before continuing.

.. code-block:: bash

   sha256sum -c SHA256SUMS.txt &&
       tar -xzf psiFinder-latest-linux-x86_64.tar.gz &&
       cd psiFinder-latest

Install
----------

For an interactive installation, run ``bash install.sh``. It offers to
download reference data. The alternative below accepts the default
installation path and postpones that download. **Choose one installation method.**

.. code-block:: bash

   bash install.sh -y -s
   export PATH="$HOME/.local/bin:$PATH"
   cd "$HOME/.local/opt/psiFinder"
   ./psiFinder --runtime-check

The default application directory is ``~/.local/opt/psiFinder``. The installer
creates ``~/.local/bin/psiFinder`` and a desktop entry. Add the PATH line to
your shell profile if you want the command in subsequent sessions.

For a different location, use ``bash install.sh -p "$HOME/Science Apps/psiFinder"``
from the unpacked folder. Choose a writable parent and use the same quoted path
throughout this guide. Keep the launcher, executable, libraries and scripts together.

.. _global-configuration:

Set up the analysis environment
----------------------------------

Load Conda
~~~~~~~~~~~~~

With an existing Linux Conda installation available on your PATH, run
``source "$(conda info --base)/etc/profile.d/conda.sh"`` and continue to
the local tools. Otherwise, the following commands create an open-source
Conda installation from conda-forge. Start with an empty bootstrap directory.

.. code-block:: bash

   mkdir -p "$HOME/.local/share/psiFinder/bootstrap"
   cd "$HOME/.local/share/psiFinder/bootstrap"
   curl -fLsS --retry 3 https://micro.mamba.pm/api/micromamba/linux-64/latest -o micromamba.tar.bz2
   tar -xjf micromamba.tar.bz2 bin/micromamba
   MAMBA_ROOT_PREFIX="$PWD/mamba" bin/micromamba create --no-rc -p "$PWD/conda" \
       --override-channels -c conda-forge conda python=3.12
   source "$PWD/conda/etc/profile.d/conda.sh"

Review package plans before confirming them. This route does not use
the Miniconda installer or change your global channel configuration.

Install and check the local tools
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   cd "$HOME/.local/opt/psiFinder"
   bash script/shell/0_configuration.sh --install
   conda activate "$HOME/.local/share/psiFinder/analysis-env"
   bash script/shell/0_configuration.sh --check-local

Wait for the local check to pass before running analyses. If installation
is interrupted, correct any reported problem and repeat the install command.
The installer can reuse cached packages and repair the dedicated environment.

.. _online-setup:

Add online enrichment
~~~~~~~~~~~~~~~~~~~~~~~~

Run both commands from the installation directory with the analysis environment
active. Repeat them after upgrading to ensure human and mouse annotation
packages and the pathway download dependencies are present.

.. code-block:: bash

   bash script/shell/0_configuration.sh --install-online
   bash script/shell/0_configuration.sh --check

The installer needs network access to the relevant Conda and Bioconductor
packages, including ``org.Hs.eg.db`` and ``org.Mm.eg.db``.
The **CHECK** button diagnoses dependencies without installing packages or
submitting genes. A local pass permits local work even when the optional
online check reports missing packages. For a live test, follow the
:doc:`pseUfun example <Ψ-sites Functional Enrichment>`.

.. image:: /images/Configuration.png
   :align: center
   :alt: Global configuration window for checking installed dependencies

.. _reference-download:

Download the reference data
------------------------------

Skip this step if the interactive installer already verified the references.
The downloader fetches the hg38 FASTA, its FAI and GENCODE v32 GTF.
The FAI permits sequence lookup. STAR uses a separate alignment index.

.. code-block:: bash

   cd "$HOME/.local/opt/psiFinder"
   bash script/shell/download_reference_data.sh

The downloader verifies uncompressed file sizes and SHA-256 hashes
against ``script/data/reference_data_manifest.tsv``. The genome is under
``snakemake/genome/`` and the GTF under ``snakemake/script/metagene/``.
The site annotation BED files are bundled under ``script/data/``.

.. _the-reference-data-download-was-interrupted:

Resume an interrupted download
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Rerun the same command without ``-f``. Use one downloader per installation.
The default range downloader retries interrupted transfers and can fall
back to a single connection. For a restrictive network, try the following.

.. code-block:: bash

   PSIFINDER_DOWNLOAD_JOBS=1 bash script/shell/download_reference_data.sh

The setting accepts 1 to 12. If your institution maintains a mirror,
set ``PSIFINDER_DATA_BASEURL`` to its base URL. Keep TLS certificate
verification enabled. Check the system clock, CA certificates and proxy
configuration if a certificate error persists.

.. _optional-the-demonstration-dataset:

Optional demonstration reads
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The `separate Figshare test dataset <https://figshare.com/ndownloader/files/67470033>`_
is optional and large. A request can take time while the archive is
prepared. Download and extract it independently if needed. The current
Linux bundle has no test-data downloader. For paired files, read
:doc:`Quality Control` before choosing the input to Quick Start.

Ways to start psiFinder
--------------------------

.. _minimal-working-sequence:
.. _a-machine-with-its-own-display:

Start a new session
~~~~~~~~~~~~~~~~~~~~~~

In a new terminal, load the same Conda installation used during setup.
For the bootstrap above, run the following.

.. code-block:: bash

   source "$HOME/.local/share/psiFinder/bootstrap/conda/etc/profile.d/conda.sh"
   conda activate "$HOME/.local/share/psiFinder/analysis-env"
   cd "$HOME/.local/opt/psiFinder"
   ./psiFinder --display-check
   ./psiFinder

The desktop launcher can locate the dedicated environment if no Conda
environment is active. Always start the application through ``psiFinder``. The internal
``psiFinder-bin`` bypasses launcher checks. On small displays, press **Alt+T** to reach **Tools**.
Use the outer scrollbars for fields and buttons beyond the window.
The description at the top of a tool can scroll independently.

.. _a-remote-server-through-x11-forwarding:

Use an X11 connection
~~~~~~~~~~~~~~~~~~~~~~~~

With a local X server and SSH forwarding enabled on the remote host, connect
using ``ssh -X user@host``. Run ``./psiFinder --display-check`` from the installation
directory in that session. If the connection fails, check forwarding and
``xauth``. Preserve the DISPLAY and authorization settings supplied by SSH.

.. _running-from-the-command-line:
.. _no-display-at-all-run-the-pipeline-directly:

Run on a server without a display
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Omit the GUI launch. Use :doc:`the Quick Start configuration and commands <snakemake pipline>`
or the module examples with the environment active. The diagnostic
``--offscreen`` switch cannot operate the interactive workflow for you.

Troubleshooting
------------------

.. _any-version-glibc-x-y-not-found-message:
.. _the-interface-still-refuses-to-start:

**The interface cannot load.** Run ``./psiFinder --runtime-check``. It works
without a display. Check the Ubuntu libraries above and whether the bundled
runtime is present. If available, test ``PSIFINDER_RUNTIME=bundled ./psiFinder``.
Keep the entire installation directory intact.

.. _could-not-connect-to-display-or-authorization-required:
.. _qt-glx-qglx-findconfig-warnings-on-startup:

**The runtime check passes but the window does not open.** Use
``./psiFinder --display-check`` to test display access separately.
On WSL2, verify that GUI applications can open in this session.
If X11 works but GLX is unavailable, consult the launcher diagnostics
in ``./psiFinder --launcher-help`` before changing any graphics settings.

.. _the-interface-starts-but-a-script-reports-missing-tools:
.. _the-interface-starts-but-buttons-cannot-find-the-scripts:
.. _check-seems-to-stall-on-one-package:

**An analysis reports missing tools.** Return to the installation root,
activate the analysis environment and run ``--check-local`` or ``--check``
with ``script/shell/0_configuration.sh``. Use the corresponding install
command above to repair dependencies. For a failed job, check the current
log and exit status before using any older output files.

Uninstall
------------

Back up reference files, configurations, ``runs/``, logs and any other
results inside the installation first. Verify the exact installation path.
The following example removes the default application and its shortcuts.

.. code-block:: bash

   rm -rf ~/.local/opt/psiFinder
   rm -f ~/.local/bin/psiFinder
   rm -f ~/.local/share/applications/psiFinder.desktop
   if command -v update-desktop-database >/dev/null 2>&1; then
       update-desktop-database "$HOME/.local/share/applications"
   fi

The dedicated Conda environment is separate. If it is no longer needed,
remove it with ``conda env remove -p "$HOME/.local/share/psiFinder/analysis-env"``.
