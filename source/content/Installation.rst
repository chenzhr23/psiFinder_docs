Installation
=============

``Remember`` -- :red:`Currently, psiFinder are available only for Unix-based system!`

.. contents::
    :local:

psiFinder identifies, annotates and predicts targets for pseudouridine (Ψ)
modification sites. The release archive contains the Qt interface, all analysis
scripts and the project's own BED annotation files. The hg38 genome and the
GENCODE annotation add roughly 4.7 GB of public data and are downloaded on
demand during installation.

Requirements
--------------------

.. list-table::
   :header-rows: 1
   :widths: 22 34 44

   * - Item
     - Requirement
     - Notes
   * - Operating system
     - Linux x86_64
     - WSL2 works as well
   * - glibc
     - 2.34 or newer
     - Hard requirement for the interface; check with ``ldd --version``
   * - Disk space
     - About 1.1 GB unpacked, about 6 GB with reference data
     - Results need extra space
   * - Network
     - Needed for reference data and conda dependencies
     -
   * - Graphical display (optional)
     - An X11 display, or ``ssh -X/-Y`` forwarding
     - The full analysis also runs without a display

The command-line analysis needs only glibc 2.14, so results can still be
produced on hosts where the interface refuses to start.

Check the host first:

.. code:: bash

    uname -s -m           # expect Linux x86_64
    ldd --version | head -1
    cat /etc/os-release | head -3
    df -h ~               # confirm free space

.. tip:: If you prefer to script the analysis in R instead of using the desktop
   interface, the same toolkit is available as an R package. See
   :doc:`RpsiFinder R package`.

psiFinder download
--------------------
psiFinder is free and open to all users.

Download psiFinder and decompress it into a directory whatever you like (download link below):

`Download latest psiFinder version for Linux x64 (chen, zhirong (2025). Deciphering pseudouridylation profiles and their biogenesis from deep sequencing data using psiFinder. figshare. Dataset. https://doi.org/10.6084/m9.figshare.30129355.v2) <https://doi.org/10.6084/m9.figshare.30129355>`_

Unpack
--------------------

.. code:: bash

    # verify integrity (recommended)
    sha256sum -c SHA256SUMS.txt

    tar -xzf psiFinder-latest-linux-x86_64.tar.gz
    cd psiFinder-latest
    ls

Layout after unpacking:

.. code:: text

    psiFinder                    command that starts the interface (launcher script)
    psiFinder-bin                the real executable; must stay beside script/ and config/
    bin/psiFinder-launcher.sh    the launcher itself; psiFinder and AppRun are copies of it
    install.sh                   installer
    build_on_host.sh             rebuild the interface locally as a last resort
    fix_runtime_compat.sh        check the runtime and repair it if the bundle is incomplete
    script/                      analysis scripts, grouped as shell r perl python bin data lib vendor
    snakemake/                   Snakemake workflow and its working directories
    config/  log/                runtime parameters and logs (empty at first)
    lib/  plugins/  qt.conf      Qt runtime
    src/                         interface sources, for a local rebuild
    doc/                         third-party licences

Install
--------------------

.. code:: bash

    bash install.sh

The default target is ``~/.local/opt/psiFinder``. The installer also creates the
launch command ``~/.local/bin/psiFinder`` and registers a desktop menu entry.

Common options:

.. code:: bash

    bash install.sh -p /opt/psiFinder     # custom installation directory
    bash install.sh -y                    # accept all defaults, no questions
    bash install.sh -s                    # skip the reference data download for now
    bash install.sh -y -s                 # unattended: install and stop there
    bash install.sh -h                    # help

``install.sh`` performs these steps in order: check the system and glibc version,
check the host libraries Qt needs, detect a graphical display, copy files into
the installation directory, make the scripts executable, create writable
directories such as ``config/`` and ``log/``, generate the launcher and desktop
entry, and finally ask whether to download the reference data.

If it reports that ``~/.local/bin`` is not on your PATH:

.. code:: bash

    echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc
    source ~/.bashrc

If it reports missing ``libSM.so.6``, ``libICE.so.6``, ``libX11.so.6`` or ``libxcb.so.1``:

.. code:: bash

    # Debian / Ubuntu
    sudo apt-get install -y libsm6 libice6 libx11-6 libxcb1
    # RHEL / Rocky / CentOS
    sudo dnf install -y libSM libICE libX11 libxcb

Download the reference data
-----------------------------

``install.sh`` offers to do this. If you skipped it, it can be done at any time:

.. code:: bash

    cd ~/.local/opt/psiFinder
    bash script/shell/download_reference_data.sh

The download is about 4.7 GB and provides the hg38 genome
(``snakemake/genome/hg38.fa``) with its indexes, plus the GENCODE v32 annotation
(``snakemake/script/metagene/``). The script downloads file by file and verifies
sizes, so re-running it after an interruption fetches only what is missing.

Options:

.. code:: bash

    bash script/shell/download_reference_data.sh -d /opt/psiFinder   # installation root
    bash script/shell/download_reference_data.sh -f                  # force a fresh download
    bash script/shell/download_reference_data.sh -h                  # help

The file list lives in ``script/data/reference_data_manifest.tsv``, and the default
URLs are the real public upstream sources from UCSC and EBI. No psiFinder project
mirror is contacted during installation.

Optional: the demonstration dataset
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A published test dataset (paired-end CMC and BEU FASTQ libraries, SH-SY5Y total
RNA, about 12 GB) accompanies the psiFinder paper on figshare. It is optional:
use it to try the full workflow before committing your own data. Inside the
interface it is available as ``File > Download test data``; from the command line:

.. image:: /images/Download.png
   :align: center

.. code:: bash

    bash script/shell/download_test_data.sh                  # to the psiFinder parent directory
    bash script/shell/download_test_data.sh -d /data/psi     # somewhere with more space
    bash script/shell/download_test_data.sh -h               # all options

The files land in a ``psiFinder_test_data/`` directory. About 25 GB of free space
is needed while the zip archive is unpacked; an interrupted transfer resumes on
the next run. The default public download link is:

.. code:: text

    https://figshare.com/ndownloader/files/67470033

The script follows the figshare ndownloader-link method: it sends a real GET
request to that public link and follows the redirect to the storage backend. A
mirror can be set with ``PSIFINDER_TEST_DATA_URL``; it must point to a direct
public URL that downloads the same zip file.

Because the archive is large, figshare stages it on its own side before serving
it. The first request is answered with ``HTTP 202 Accepted`` and no content, which
means "accepted, not ready yet". The script recognises this, waits, and retries
for up to ten minutes, reporting each attempt so the wait is visible. If it is
still not ready by then, nothing is wrong with your machine: run the download
again later.

Two failures are reported distinctly. ``HTTP 403`` means either that this network
cannot reach figshare or that the record is not public; opening the record in a
private browser window tells the two apart, since a download that succeeds there
points at a restriction on the network rather than on the record. ``HTTP 404``
means the file id is no longer valid. In both cases nothing partial is left
behind. The script does not use ``HEAD``, ``wget --spider``, or temporary S3 URLs.
On a machine whose network blocks figshare, set ``PSIFINDER_TEST_DATA_URL`` to
another public direct zip URL and run the script again.

Ways to start psiFinder
-------------------------

A machine with its own display
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code:: bash

    cd ~/.local/opt/psiFinder
    ./psiFinder

Or simply ``psiFinder`` if ``~/.local/bin`` is on your PATH, or the entry in the
desktop application menu.

.. image:: /images/psiFinder.png
   :align: center

A remote server, through X11 forwarding
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This is the least effort when your own computer runs an X server, and nothing
has to be installed on the server. Log in with forwarding enabled:

.. code:: bash

    ssh -Y user@server         # if -Y is refused, try -X
    cd ~/.local/opt/psiFinder
    ./psiFinder

Your own computer needs an X server: Linux already has one, macOS uses XQuartz,
Windows uses WSLg, VcXsrv or Xming. Verify that forwarding is active with
``echo $DISPLAY``; an empty result means it is not.

.. warning::

    Do not set ``DISPLAY`` by hand on the server. ``ssh -Y`` creates the tunnel and
    sets the variable itself, and the value it chooses looks like ``localhost:10.0``.
    The value ``:0`` means something entirely different: the screen physically
    attached to the server. Exporting ``:0`` therefore never reaches VcXsrv or Xming
    on your own computer, and produces one of these two instead:

    .. code:: text

        Authorization required, but no authorization protocol specified
        qt.qpa.xcb: could not connect to display :0

If ``echo $DISPLAY`` is still empty right after ``ssh -Y``, forwarding was never
established and no ``export`` can substitute for it. The server then needs two
things from its administrator: ``X11Forwarding yes`` in ``/etc/ssh/sshd_config``,
and the ``xauth`` command, which comes from ``xorg-x11-xauth`` on the RHEL family
and ``xauth`` on the Debian family. Without ``xauth`` the server cannot hand out
the cookie, so ``ssh -Y`` leaves ``DISPLAY`` empty without reporting an error.

The ``-Y`` on the ssh command line is the one part that cannot be automated from
inside the bundle, because the tunnel has to exist before psiFinder starts. What
the launcher does handle by itself is finding a display that is already reachable
even though ``DISPLAY`` is unset. Before giving up it tries, in order, the Windows
host across the WSL2 default gateway, the address from ``/etc/resolv.conf``, the
local X socket ``/tmp/.X11-unix/X0``, and ``127.0.0.1:0.0``. Each candidate is
first checked for an open port 6000, then confirmed with a real connection made by
the psiFinder executable itself, so a candidate is only used when the display truly
accepts it. This is what makes the common case work with no setup: start VcXsrv
or Xming on Windows, run ``./psiFinder`` from WSL, and the window appears.

With VcXsrv, tick "Disable access control" in XLaunch and allow it through the
Windows firewall. Without those two the server is running but refuses the
connection, which looks the same as having no server at all.

To see what the launcher finds, without starting the interface:

.. code:: bash

    ./psiFinder --display-check

It prints the display it would use and why, or the list of candidates it tried.
It also classifies the current ``DISPLAY`` as local, forwarded or remote, reports
whether this login holds an X authority cookie, and, when the display does not
work, says whether nothing was listening or an X server answered and refused the
connection.

A ``DISPLAY`` inherited from the session is verified with a short handshake rather
than trusted, because setting the variable is easy and does not create a display.
When it turns out to be unusable the launcher explains why and, unless the search
is disabled, still looks for a display that does work. ``PSIFINDER_TRUST_DISPLAY=1``
skips the check and uses ``DISPLAY`` as is; ``PSIFINDER_NO_DISPLAY_SCAN=1`` skips
the search for other displays.

The check only blocks the launch on a definite answer: nothing was listening, or
an X server answered and refused the connection. If the check itself fails for an
unrelated reason, the launcher says the result was inconclusive and starts on the
session's ``DISPLAY`` anyway, on the grounds that a working forwarded display must
never be turned away by a failed test. Should that ever go wrong on a particular
host, ``PSIFINDER_TRUST_DISPLAY=1 ./psiFinder`` bypasses the check completely.

One more thing is adjusted for a forwarded display. The xcb platform plugin
normally loads an OpenGL integration and asks GLX for a framebuffer config; over
X11 forwarding there is usually no GLX capable of serving it, and Qt prints a
``qt.glx: qglx_findConfig`` warning for every attempt. The launcher asks the
display first, using ``glxinfo`` or ``xdpyinfo`` when either is installed and the
kind of display otherwise, and skips that integration only when GLX cannot serve
it. Hardware acceleration is therefore kept wherever it actually works. Set
``PSIFINDER_KEEP_GL=1`` to load the integration regardless.

No display at all, run the pipeline directly
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This is the recommended route on a compute server. No display, no forwarding,
and the job survives a dropped connection.

Running ``./psiFinder`` without a display does not crash. It searches for a
reachable X server first, and only when nothing answers does it print both
options above and exit.

Launcher switches:

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - Switch
     - Purpose
   * - ``./psiFinder``
     - start on whatever display is available, searching if ``DISPLAY`` is unset
   * - ``./psiFinder --display-check``
     - report the display that would be used, then stop
   * - ``./psiFinder --offscreen``
     - render with no display at all, for scripted checks
   * - ``./psiFinder --minimal``
     - smallest platform plugin, for diagnostics
   * - ``./psiFinder --launcher-help``
     - show the switch list
   * - ``PSIFINDER_QPA=<plugin>``
     - environment variable that forces a Qt platform plugin
   * - ``PSIFINDER_NO_DISPLAY_SCAN=1``
     - environment variable that disables the display search
   * - ``PSIFINDER_TRUST_DISPLAY=1``
     - environment variable that uses ``DISPLAY`` without checking it first
   * - ``PSIFINDER_KEEP_GL=1``
     - environment variable that keeps the Qt OpenGL integration even when GLX looks unusable

Global configuration
---------------------------
Before uploading data, you should first configure the operating environment of
the software. Once the interface is up, click **CHECK** first. It runs
``script/shell/0_configuration.sh``, which brings the analysis dependencies into
the conda base environment: perl, R and its packages, snakemake, seqtk, flash,
fastx_toolkit, cutadapt, STAR, samtools, bedtools, homer, miranda, minion and
others.

.. image:: /images/Configuration.png
   :align: center

CHECK works in two phases. It first determines what is missing without touching
the network: one command lookup per tool, one ``perl -M`` per Perl module, one
import per Python module, and a single R session that lists every installed R
package at once. Everything that is missing is then installed in one conda
transaction. On a host where the toolchain is already present, CHECK installs
nothing and finishes in seconds.

If the combined transaction does not solve, it is split into four groups (tools
and Python packages, R and CRAN packages, Bioconductor packages, Perl modules)
and only the packages of a failing group are retried individually, so a single
unsatisfiable recipe cannot hold back the aligners. A failure that applies to
every package, such as an unreachable repository or a channel that requires an
interactive Terms of Service acceptance, is recognised and stops the remaining
attempts instead of repeating a slow failure fifty times. Whatever could not be
installed is listed at the end together with a ``conda install`` command you can
copy.

Only conda-forge and bioconda are used. The Anaconda-hosted channels
(``defaults``, ``anaconda``, ``r``) require an interactive Terms of Service
acceptance and would abort the solver with ``CondaToSNonInteractiveError``.

The configuration window keeps the CHECK process in a separate process group and
streams stdout and stderr into the log panel. Long conda operations print a
progress line every 15 seconds, so the log never looks frozen. Press **Cancel**
only if you want to stop configuration: psiFinder asks for confirmation,
terminates the whole process tree, and then rolls back package-manager changes
where the recorded snapshot allows it.

A system Perl is accepted as is; conda Perl is only installed when no Perl
executable exists at all. R, in contrast, is expected to come from conda,
because the pipeline relies on the conda build of R and its packages.

The dependency set is large, around fifty packages including R, CRAN and
Bioconductor. What resolves that set decides whether CHECK finishes in minutes or
appears to stall for an hour, so CHECK picks an install engine before installing
anything:

1. ``mamba``, if the host already has it. Nothing has to be downloaded, and it uses
   the same prefix and the same channels as conda.
2. conda with the libmamba solver, when the conda build understands ``--solver``.
   libmamba is looked for inside the conda base environment rather than through
   the ``python`` found on ``PATH``, because that is usually a different
   interpreter and would report libmamba as missing even when it is installed.
   When it is absent, ``conda-libmamba-solver`` is installed first; that is a
   small, quick transaction and it pays for itself on the large one that follows.
   Set ``PSIFINDER_SKIP_LIBMAMBA_INSTALL=1`` to skip this step.
3. micromamba. A conda older than 23.10 has no ``--solver`` option at all, so the
   solver cannot be switched there and its classic solver does not converge even
   on a single ``r-base`` request. micromamba is a single static binary, so
   getting it is a plain download with no dependency resolution involved. It is
   cached in ``script/vendor/`` and installs into the same prefix from the same
   two channels. Set ``PSIFINDER_SKIP_MICROMAMBA=1`` to forbid this.
4. conda with the classic solver, as the last resort. The log says so plainly and
   prints the two commands that make the host fast again.

The install strategy then follows the engine. mamba, micromamba and conda with
libmamba each take the whole set in one transaction: one metadata download and one
solve. The classic solver cannot resolve a set that size in any reasonable time,
so it goes straight to smaller groups instead of spending the time budget on an
attempt that is not expected to finish. ``r-base`` is always installed first,
because it fixes the R ABI that every ``r-*`` and ``bioconductor-*`` package links
against, followed by tools and Python packages, CRAN packages, Bioconductor
packages and Perl modules. Only the packages of a group that failed are retried
one at a time, so a single unavailable package cannot hide the ones that would
have installed.

Whichever engine runs, the packages, versions and channels are the same, so
analysis results do not depend on this choice.

conda itself is installed by ``script/shell/conda_setup.sh``, which always
downloads the current installer; no installer copy is shipped inside the archive,
which keeps it smaller and means the conda you get is never older than the day you
run CHECK. Miniforge is preferred because it defaults to conda-forge only.
Miniconda is the fallback. If the existing conda is older than 23.10, it is
updated in place with ``-b -u``, which keeps already created environments and their
packages intact while bringing the conda front end up to date. This step needs
outbound HTTPS.

The behaviour can be tuned with environment variables exported before starting
psiFinder:

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - Variable
     - Effect
   * - ``PSIFINDER_INSTALL_ENGINE``
     - force the engine, ``mamba``, ``micromamba`` or ``conda``; the default is the order described above
   * - ``PSIFINDER_CONDA_SOLVER``
     - force a conda solver, ``libmamba`` or ``classic``; this also stops the engine search
   * - ``PSIFINDER_SKIP_LIBMAMBA_INSTALL``
     - set to ``1`` to never install ``conda-libmamba-solver``
   * - ``PSIFINDER_SKIP_MICROMAMBA``
     - set to ``1`` to never download micromamba
   * - ``PSIFINDER_MICROMAMBA_URL``
     - alternative location for the micromamba archive
   * - ``PSIFINDER_CONDA_HOME``
     - where conda is installed, default ``~/miniconda3``
   * - ``PSIFINDER_MINIFORGE_URL``
     - alternative location for the Miniforge installer, for a mirror
   * - ``PSIFINDER_MINICONDA_URL``
     - alternative location for the Miniconda installer
   * - ``PSIFINDER_FORCE_CONDA_REINSTALL``
     - set to ``1`` to reinstall conda even when the present one is recent enough
   * - ``PSIFINDER_CONDA_TIMEOUT``
     - seconds allowed for one conda transaction, default 1800
   * - ``PSIFINDER_CONDA_HEARTBEAT_INTERVAL``
     - seconds between progress lines, default 15
   * - ``PSIFINDER_CONDA_BASEURL``
     - mirror root holding ``conda-forge`` and ``bioconda``
   * - ``PSIFINDER_CONDA_FORGE_URL``
     - full URL of the conda-forge channel
   * - ``PSIFINDER_BIOCONDA_URL``
     - full URL of the bioconda channel
   * - ``PSIFINDER_MAX_CONSECUTIVE_FAILURES``
     - stop the one-at-a-time retries after this many failures in a row, default 5

With a mirror:

.. code:: bash

    export PSIFINDER_CONDA_BASEURL="https://your-mirror.example.org/anaconda/cloud"

Behind a site proxy, export ``HTTPS_PROXY`` and ``HTTP_PROXY`` before opening
psiFinder. Clicking CHECK again after fixing the cause is safe: packages that
are already installed are not reinstalled.

After that, choose input files in the individual panels, fill in the parameters
and run. The interface writes parameters to ``config/`` and logs to ``log/``.

On the command line the same step is:

.. code:: bash

    cd ~/.local/opt/psiFinder

    # one-time dependency setup, the equivalent of CHECK in the interface
    bash script/shell/0_configuration.sh

Running from the command line
-------------------------------

The full workflow is driven by ``snakemake/psiFinder.sh``, which needs a
``quickstart_config.yml``. Two details matter, or the run is wasted:

- ``-i`` and ``-t`` take a **sample prefix** such as ``A1`` or ``A2``, not a file path.
- The raw reads must first be placed under ``snakemake/reads/``; ``cp_unzip.sh``
  handles the decompression and renaming for single-end data, ``cp_unzip_pe.sh``
  for paired-end data.
- ``-l`` selects the library layout, ``single`` (the default) or ``paired``. If the
  flag is omitted, the value of the ``library_layout`` key in the configuration is
  used, so a command-line run reproduces what the interface recorded.

The configuration file is not shipped with the release. When you fill in the
Quick start panel and run it, the interface writes two copies:
``config/<input>_versus_<treat>_quickstart_config.yml`` as a record, and
``quickstart_config.yml`` in the installation root, which is the one the Snakefile
actually reads. Command-line users can write it by hand. Keep the keys in this
order, because ``psiFinder.sh`` reads the values by position:

.. code:: yaml

    group: "Mammal"
    genome: "Homo_sapiens"
    assembly: "hg38"
    library_layout: "single"
    se_input: "/data/A1.fastq.gz"
    se_treat: "/data/A2.fastq.gz"
    se_input_prefix: "A1"
    se_treat_prefix: "A2"
    se_br5_input: "0"
    se_br3_input: "0"
    se_ad5_input: ""
    se_ad3_input: ""
    se_br5_treat: "0"
    se_br3_treat: "0"
    se_ad5_treat: ""
    se_ad3_treat: ""
    sites_identification: "true"
    sites_annotation: "true"
    sites_target_prediction: "true"
    br_remove_input: "false"
    br_remove_treat: "false"
    ad_remove_input: "false"
    ad_remove_treat: "false"
    svm: "true"
    metagene: "false"
    ann: "false"
    user_defined: "false"
    treatpre_Fold_thres: "0"
    preFold_FC_thres: "0"
    treataft_Fold_thres: "0"
    aftFold_FC_thres: "0"
    treatstoprate_thres: "0"
    stoprate_FC_thres: "0"

For a paired-end run set ``library_layout: "paired"`` and append the keys the
paired-end rules read. They are optional, so an older configuration still works:

.. code:: yaml

    pe_ad5_input_read2: ""
    pe_ad3_input_read2: ""
    pe_ad5_treat_read2: ""
    pe_ad3_treat_read2: ""
    flash_min_overlap: "10"
    flash_max_overlap: "135"
    flash_mismatch: "0.25"
    collapse_reads: "true"

Place it in the installation root, then prepare the reads and start the run:

.. code:: bash

    cd ~/.local/opt/psiFinder

    # decompress and rename into the workflow input directories
    bash snakemake/cp_unzip.sh /data/A1.fastq.gz ./snakemake/reads/input/A1.fastq \
                              /data/A2.fastq.gz ./snakemake/reads/treat/A2.fastq \
                              log/A1_versus_A2.log

    # run the workflow; -i and -t take prefixes
    bash snakemake/psiFinder.sh -i A1 -t A2 -c quickstart_config.yml -l single

Paired-end data goes through ``cp_unzip_pe.sh``, which takes seven arguments: the
two input mates and the input prefix, the two treated mates and the treated prefix,
and a log file. It stages the mates into ``snakemake/reads/input_pe/`` and
``snakemake/reads/treat_pe/``, removes any stale single-end file of the same prefix,
then starts ``psiFinder.sh`` with ``-l paired``:

.. code:: bash

    bash snakemake/cp_unzip_pe.sh /data/A1_R1.fastq.gz /data/A1_R2.fastq.gz A1 \
                                  /data/A2_R1.fastq.gz /data/A2_R2.fastq.gz A2 \
                                  log/A1_versus_A2.log

In paired-end mode the mates are trimmed, merged with FLASH and collapsed into
``snakemake/reads/{input,treat}/<prefix>.fastq`` first; from there the workflow is
identical to a single-end run, and adapter removal is disabled so the barcodes are
not cut twice.

Results appear under ``snakemake/output/``, in subdirectories named after the
analysis type and the ``A1_versus_A2`` comparison.

For long jobs, detach so a dropped connection does not stop the run:

.. code:: bash

    nohup bash snakemake/psiFinder.sh -i A1 -t A2 \
          -c quickstart_config.yml > psiFinder.out 2>&1 &
    tail -f psiFinder.out

``tmux``, ``screen`` or a batch scheduler work equally well.

Every step under ``script/shell/`` can also be run on its own, and prints its
usage when called without arguments:

.. list-table::
   :header-rows: 1
   :widths: 42 58

   * - Script
     - Purpose
   * - ``0_configuration.sh``
     - dependency check and installation
   * - ``1_QC_SE.sh`` / ``1_QC_PE.sh``
     - quality control for single-end / paired-end data
   * - ``2.0_STAR_index.sh`` / ``2.1_STAR_align.sh``
     - build the index / align
   * - ``3.0_psiFinder.sh``
     - Ψ site identification
   * - ``3.1_psiFinder_roc.sh``
     - ROC evaluation
   * - ``4_psiAnnotator.sh``
     - site annotation
   * - ``5_psiACAscan.sh``
     - ACA box scan
   * - ``snoTarDuplex.sh``
     - snoRNA target duplex prediction
   * - ``metagene.sh``, ``findMotif.sh``, ``pseudiff.sh`` and others
     - downstream analysis and plots

Minimal working sequence
--------------------------

.. code:: bash

    # 1. verify and unpack
    sha256sum -c SHA256SUMS.txt
    tar -xzf psiFinder-latest-linux-x86_64.tar.gz
    cd psiFinder-latest

    # 2. install without questions, reference data postponed
    bash install.sh -y -s

    # 3. fetch the reference data (about 4.7 GB)
    cd ~/.local/opt/psiFinder
    bash script/shell/download_reference_data.sh

    # 4. set up the dependencies
    bash script/shell/0_configuration.sh

    # 5a. with a display: open the interface; the Quick start panel writes quickstart_config.yml
    ./psiFinder
    # 5b. without a display: write quickstart_config.yml as above, prepare the reads, then run
    bash snakemake/cp_unzip.sh /data/A1.fastq.gz ./snakemake/reads/input/A1.fastq \
                              /data/A2.fastq.gz ./snakemake/reads/treat/A2.fastq \
                              log/A1_versus_A2.log
    nohup bash snakemake/psiFinder.sh -i A1 -t A2 \
          -c quickstart_config.yml -l single > psiFinder.out 2>&1 &
    # 5c. paired-end reads: one command stages the mates and starts the run
    bash snakemake/cp_unzip_pe.sh /data/A1_R1.fastq.gz /data/A1_R2.fastq.gz A1 \
                                  /data/A2_R1.fastq.gz /data/A2_R2.fastq.gz A2 \
                                  log/A1_versus_A2.log

Troubleshooting
-----------------

Any ``version 'GLIBC_x.y' not found`` message
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The release carries its own C library under ``lib/runtime/``, and the launcher
chooses between it and the host copy on every start. A GLIBC message therefore
means the automatic choice was bypassed rather than that the host is too old.
Ask the launcher what it sees:

.. code:: bash

    cd ~/.local/opt/psiFinder
    ./psiFinder --runtime-check

If it reports that the bundled runtime is present, force it and start again:

.. code:: bash

    PSIFINDER_RUNTIME=bundled ./psiFinder

If it reports the bundled runtime as absent, the copy of the release is
incomplete; extracting the published archive again is the reliable fix.

The interface still refuses to start
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Run the runtime helper. It reports which C library would be used, restores
anything a previous repair set aside, and only changes files when the interface
cannot start in any mode:

.. code:: bash

    cd ~/.local/opt/psiFinder
    bash fix_runtime_compat.sh          # add -n to report without changing anything

Files it sets aside are kept in ``lib/.disabled``, so every change is reversible.
No analysis script, binary or annotation file is touched, so results cannot
change.

As a last resort, on a host where no prebuilt combination works, rebuild the
interface from the bundled sources:

.. code:: bash

    bash build_on_host.sh -s src -b .

That installs Qt 5.15 through conda and compiles locally. If the host has no
conda, install it first, then re-run the command above:

.. code:: bash

    bash script/vendor/Miniconda3-latest-Linux-x86_64.sh

Options:

.. code:: bash

    bash build_on_host.sh -s <source dir> -b <bundle dir> [-e <conda env>] [-j <jobs>]

``could not connect to display`` or ``Authorization required``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Run ``./psiFinder --display-check`` first. It reports which display was tried and
distinguishes the two cases, which need different fixes.

**no X server is listening at that address.** Nothing is there. On a server this
almost always means ``DISPLAY`` was set by hand. ``:0`` is the screen of the
server itself, not the X server on your own computer, so starting VcXsrv or Xming
does not make ``:0`` work. Clear the variable and let ssh set it:

.. code:: bash

    unset DISPLAY
    exit                       # leave the session
    ssh -Y user@server         # reconnect with forwarding
    echo $DISPLAY              # expect localhost:10.0, never :0
    cd ~/.local/opt/psiFinder && ./psiFinder

If the address already looked like ``localhost:10.0``, forwarding existed but the
tunnel is gone: the X server on your own computer was closed, or the variable was
carried into a session that has no tunnel of its own, which is what happens inside
``screen``, ``tmux`` and ``nohup``. Start psiFinder in the forwarded login itself.

**an X server is there but this login is not authorised on it.** Something
answered and rejected the connection, reported as ``Authorization required, but
no authorization protocol specified``. Either the display belongs to another
user's session on that machine, or the X server on your own computer still has
access control switched on. With VcXsrv or Xming, tick "Disable access control"
in XLaunch and allow the program through the Windows firewall. For a forwarded
display, check that this login has a cookie:

.. code:: bash

    xauth list                 # empty output means no cookie for this session

An empty list means ``ssh -Y`` did not manage to install one; see the ``xauth``
prerequisite above.

**the probe itself failed, so the display may still work.** The check could not
reach a verdict, so it is ignored and the interface is started on the session's
``DISPLAY`` regardless. If the interface then fails to open a window, the message
Qt prints is the authoritative one; treat it as one of the two cases above. To
leave the check out of the picture entirely:

.. code:: bash

    PSIFINDER_TRUST_DISPLAY=1 ./psiFinder

In all of these cases the command-line route needs no display at all and is the
recommended way to run the analysis on a compute server.

``qt.glx: qglx_findConfig`` warnings on startup
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Two or more lines like this, followed by a window that opens normally:

.. code:: text

    qt.glx: qglx_findConfig: Failed to finding matching FBConfig for QSurfaceFormat(...)

They are harmless. Qt asked GLX for a framebuffer config, found none, and fell
back to software painting; every widget in psiFinder draws correctly that way.
The usual cause is X11 forwarding, where the connection carries no usable GLX.

Recent bundles avoid the warning by not loading the OpenGL integration when the
display cannot serve it. ``./psiFinder --display-check`` prints an ``OpenGL`` line
saying which decision was taken. If a host needs the integration anyway:

.. code:: bash

    PSIFINDER_KEEP_GL=1 ./psiFinder

The one feature that uses OpenGL directly is the optional OpenGL renderer in the
SVG viewer, under its Renderer menu. The viewer opens with the Native renderer,
which needs no OpenGL, and on a host without working GLX the OpenGL entry was
never usable in the first place.

The reference data download was interrupted
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Just run it again; the script resumes file by file:

.. code:: bash

    bash script/shell/download_reference_data.sh

The interface starts but a script reports missing tools
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Click **CHECK** in the interface, or run
``bash script/shell/0_configuration.sh`` on the command line.

The interface starts but buttons cannot find the scripts
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The interface resolves ``script/``, ``config/`` and ``snakemake/`` relative to the
directory holding its own executable, so ``psiFinder-bin`` has to sit beside those
directories. Copying ``psiFinder-bin`` somewhere on its own breaks this. Copy the
whole directory instead, or install with ``install.sh``. Confirm the layout:

.. code:: bash

    cd ~/.local/opt/psiFinder
    ls -d psiFinder-bin script config snakemake

CHECK seems to stall on one package
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A line such as ``Collecting package metadata (current_repodata.json)`` that does
not move for many minutes means the classic conda solver is at work. Look for the
engine line near the top of the log:

.. code:: text

    [psiFinder] Install engine: mamba (already installed, ...)
    [psiFinder] Install engine: micromamba (...)
    [psiFinder] Solver: libmamba
    [psiFinder] Install engine: conda with the classic solver, which is the slow path.

The first three are the fast paths and need nothing from you. Only the last one
stalls. It is reached when the host has no mamba, conda is too old for
``--solver``, and micromamba could not be downloaded. Either of these fixes it:

.. code:: bash

    conda update -n base -c conda-forge conda      # gains the libmamba solver
    conda install -n base -c conda-forge mamba     # or install mamba directly

A conda older than 23.10 has no ``--solver`` option at all, so on such a host
switching the solver is impossible and even a single ``r-base`` request may never
converge. That is why CHECK falls back to micromamba there. If the fallback was
blocked by a missing network, allow the download or set a mirror:

.. code:: bash

    export PSIFINDER_MICROMAMBA_URL="https://your-mirror.example.org/micromamba.tar.bz2"

Nothing is lost by clicking CHECK again. Packages that are already installed are
not reinstalled, and a transaction that runs past ``PSIFINDER_CONDA_TIMEOUT``
(default 1800 seconds) is stopped and retried in smaller groups rather than left
running.

Uninstall
-----------

.. code:: bash

    rm -rf ~/.local/opt/psiFinder
    rm -f ~/.local/bin/psiFinder
    rm -f ~/.local/share/applications/psiFinder.desktop
    update-desktop-database ~/.local/share/applications 2>/dev/null

The conda environments and the downloaded reference data live outside the
installation directory; review them before removing anything.
