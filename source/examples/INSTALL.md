# psiFinder v1.0.0 Installation and Usage Guide

This document records the complete procedure, with every command, from unpacking
`psiFinder-latest-linux-x86_64.tar.gz` to producing a first set of results.

psiFinder identifies, annotates and predicts targets for pseudouridine (Psi)
modification sites. The release archive contains the Qt interface, all analysis
scripts and the project's own BED annotation files. The hg38 genome and the
GENCODE annotation add roughly 4.7 GB of public data and are downloaded on
demand during installation.

---

## 0. Requirements

| Item | Requirement | Notes |
| --- | --- | --- |
| Operating system | Linux x86_64 | WSL2 works as well |
| glibc | 2.34 or newer | Hard requirement for the interface; check with `ldd --version` |
| Disk space | About 1.1 GB unpacked, about 6 GB with reference data, results extra | |
| Network | Needed for reference data and conda dependencies | |
| Graphical display (optional) | An X11 display, or `ssh -X/-Y` forwarding | The full analysis also runs without a display |

On Ubuntu 24.04 install these system packages first. Use an administrator
for this step only. On other distributions install equivalent libraries,
fonts, download tools, samtools, XML::Simple and mutool.

```bash
sudo apt-get update
sudo apt-get install -y ca-certificates curl python3 bzip2 xz-utils libsm6 libice6 libx11-6 libxcb1 libgl1 libharfbuzz0b libfontconfig1 libfreetype6 libx11-xcb1 fonts-dejavu-core x11-utils xauth samtools libxml-simple-perl mupdf-tools
```

Budget additional storage for the dependency cache and environment (allow
at least 15 GB), temporary downloads, FASTQ, BAM and results. Whole-genome
hg38 STAR indexing also needs additional disk space and RAM. The interface,
Quick Start and command-line indexer use the same settings for new builds.
They check total RAM, visible cgroup limits, available memory and free disk.
On WSL, check the Windows drive hosting the virtual disk as well. Keep other
memory-intensive programs closed while indexing and run one full job at a time.

| Mode for the supplied hg38 FASTA | Resources and settings |
| --- | --- |
| Standard | Plan for 40 GB RAM and 50 GB free disk. The minimum checks are 28 GB each for total RAM, available RAM and free disk. STAR uses a dense suffix array and a 14-base prefix. |
| Compact | Allow at least 16 GB RAM with 15 GB available, at least 19 GB available RAM and free swap combined, and 32 GB free disk. STAR uses a 12-base prefix, suffix array stride 3, up to six threads and a 12 GB generation budget. Alignment uses up to three threads and a 1.5 GB BAM sort budget. |

GB here means 1,000,000,000 bytes. The STAR generation budget controls sorting,
and **does not cap peak process memory** during splice junction insertion.
Leave extra headroom for large samples and long reads. Compact mode indexes
all FASTA sequences. Use an empty directory on a Linux filesystem supporting
hard links. First STAR builds a FASTA index. A second invocation adds the
GTF using `--sjdbInsertSave All` and `--readMapNumber 0`, without sample reads.
The final index includes both stage logs (`psiFinder.genome.log` and
`Log.out`). On WSL, swap may also consume space on the Windows system drive.
For stride 3 with a 12-base prefix, both alignment entry points allow 300
seeds per window to avoid dropping reads in repetitive regions. Other indices
keep the previous limit of 100. The 30-locus reporting limit is unchanged.
Sparse searching can slow mapping and affect individual alignments. Use the
same index for all compared samples. For exact replication of a previous
analysis, retain the original index, STAR version and mapping parameters.

The default `PSIFINDER_STAR_INDEX_MODE=auto` selects compact mode when the
detected memory limit is below 28 GB. To request a mode for a new index,
set `export PSIFINDER_STAR_INDEX_MODE=standard` or
`export PSIFINDER_STAR_INDEX_MODE=compact` before launching the program.
Other FASTA sizes retain the length-based prefix up to 14 bases (11 for chr21).
Resource failures appear in the run log or in
`snakemake/logs/star/star_index_hg38.log`. Only if the reported limits are
incorrect, `PSIFINDER_STAR_PREFLIGHT=warn` makes the check advisory.

New builds with the exact supplied FASTA and GENCODE v32 GTF use a temporary
annotation copy. Versioned accessions are translated to their matching UCSC
sequence names. Annotation records for sequences absent from the FASTA cannot
be indexed. See `psiFinder.annotation.tsv` in the index directory for direct
matches, aliases and exclusions. The original FASTA and GTF stay unchanged.
Only STAR indexing uses this translation. Custom annotations keep their own
sequence names. A compatible existing Quick Start index is reused without
changing it. To apply new settings or the additional annotations, use a fresh
index directory or a separate fresh installation for Quick Start.

Check the host first:

```bash
uname -s -m           # expect Linux x86_64
ldd --version | sed -n '1p'
cat /etc/os-release | head -3
df -h ~               # confirm free space
```

---

## 1. Unpack

```bash
# verify integrity (recommended)
sha256sum -c SHA256SUMS.txt

tar -xzf psiFinder-latest-linux-x86_64.tar.gz
cd psiFinder-latest
ls
```

From the unpacked directory, check the product version before installation.
This command also works on a server without a display.

```bash
./psiFinder --version
```

Expected output is `psiFinder v1.0.0`. After installation, run
`psiFinder -v` on your PATH or open **Help → About** in the interface.
**About Qt** shows the version of the Qt library. Use `./psiFinder --runtime-check`
and `./psiFinder --display-check` to check the graphical runtime and display.
A version query alone does not test either one.

See [CHANGELOG.md](CHANGELOG.md) for release notes. Keep the archive checksum
with the version number when recording an analysis.

Layout after unpacking:

```text
psiFinder                    command that starts the interface (launcher script)
psiFinder-bin                the real executable; must stay beside script/ and config/
bin/psiFinder-launcher.sh    the launcher itself; psiFinder and AppRun are copies of it
CHANGELOG.md                 release history and reproducibility notes
install.sh                   installer
build_on_host.sh             rebuild the interface locally as a last resort
fix_runtime_compat.sh        check the runtime and repair it if the bundle is incomplete
script/                      analysis scripts, grouped as shell r perl python bin data lib vendor
snakemake/                   Snakemake workflow and its working directories
config/  log/                runtime parameters and logs (empty at first)
lib/  plugins/  qt.conf      Qt runtime
src/                         interface sources, for a local rebuild
doc/                         third-party licences
```

---

## 2. Install

```bash
bash install.sh
```

The default target is `~/.local/opt/psiFinder`. The installer also creates the
launch command `~/.local/bin/psiFinder` and registers a desktop menu entry.

Common options:

```bash
bash install.sh -p "$HOME/Science Apps/psiFinder"   # custom installation directory
bash install.sh -y                    # accept all defaults, no questions
bash install.sh -s                    # skip the reference data download for now
bash install.sh -y -s                 # unattended: install and stop there
bash install.sh -h                    # help
```

For `-p`, choose a directory whose parent you can create or write to.
The installer stages files next to the destination. A standard user normally
cannot write to `/opt`. Keep the quotes for paths with spaces. In later sections
use `cd "$HOME/Science Apps/psiFinder"` instead of the default directory
if you followed the custom example. Use the same path when uninstalling.

`install.sh` performs these steps in order: check the system and glibc version,
check the host libraries Qt needs, detect a graphical display, copy files into
the installation directory, make the scripts executable, create writable
directories such as `config/` and `log/`, generate the launcher and desktop
entry, and finally ask whether to download the reference data.

If it reports that `~/.local/bin` is not on your PATH:

```bash
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc
source ~/.bashrc
```

If a host library is missing, install the packages in section 0.
Run `./psiFinder --runtime-check` to verify interface loading offscreen.
This works even with an unset or unreachable DISPLAY. Use `./psiFinder --display-check`
separately to test the display connection.

---

## 3. Download the reference data

`install.sh` offers to do this. If you skipped it, it can be done at any time:

```bash
cd ~/.local/opt/psiFinder
bash script/shell/download_reference_data.sh
```

The extracted data total about 4.7 GB and provide the hg38 genome
(`snakemake/genome/hg38.fa`) with its FAI index (the STAR index is generated separately), plus the GENCODE v32 annotation
(`snakemake/script/metagene/`). The script downloads file by file and verifies
uncompressed sizes and SHA-256 digests, so re-running it after an interruption fetches only what is missing.

Options:

```bash
bash script/shell/download_reference_data.sh -d "$HOME/Science Apps/psiFinder"   # custom installation root
bash script/shell/download_reference_data.sh -f                  # force a fresh download
bash script/shell/download_reference_data.sh -h                  # help
```

With curl and Python 3.8 or later, the official downloads use up to eight
parallel connections for hg38. GENCODE defaults to one resumable stream to
reduce repeated TLS handshakes. Each parallel response is
checked against its requested byte range. Only consecutive data are
appended to the resumable .gz.part file. Transient interruptions are
retried up to four times per range with backoff. When ranges are unavailable
or retries are exhausted the downloader attempts a single connection.
The final size and SHA-256 checks apply to both methods. Python is
optional for downloading. Mirrors use a single connection by default.

To limit network use set PSIFINDER_DOWNLOAD_JOBS to an integer from 1
(single connection) to 12, for example before running install.sh or
the download command. Use a lower value if the server limits requests.
For a local mirror, set PSIFINDER_DATA_BASEURL as shown below. No settings
are written to your shell profile.

For a serial curl download, the helper makes up to ten attempts after
a connection failure or truncated response. It waits 2, 5, 10, 20, 35,
50 and then 60 seconds between attempts, up to the limit. Each invocation
reports its starting byte offset. If the server refuses to resume, a new
transfer restarts separately. A complete saved gzip stream is verified
before reuse. No reference is installed until the expected size and
SHA-256 match. If the network remains unavailable, rerun without `-f`.
For a certificate error, check the clock and CA certificates. Keep TLS
verification enabled.

If your site keeps a local mirror, set an environment variable instead of
editing the script:

```bash
export PSIFINDER_DATA_BASEURL="https://mirror.example.org/psiFinder"
bash script/shell/download_reference_data.sh
```

The file list lives in `script/data/reference_data_manifest.tsv`.

---

## 4. Ways to start psiFinder

### 4.1 A machine with its own display

```bash
cd ~/.local/opt/psiFinder
./psiFinder
```

Or simply `psiFinder` if `~/.local/bin` is on your PATH, or the entry in the
desktop application menu.

On a small display, open **Tools** (Alt+T) to reach commands beyond the
visible toolbar. Tool windows use the available desktop area. If a form
is taller or wider, use its outer scrollbars to reach the remaining inputs
and action buttons. The description at the top can scroll independently.

### Quick Start results on a minimal desktop

In the three Quick Start table previews, **Ctrl+A** selects only loaded rows.
For tables up to 16 MiB, press **Ctrl+End** to load the remaining rows or
**Copy full table** (Alt+T) to copy the file directly. For larger files, open
the path below the preview to work with the complete table. Scrolling still
loads additional rows in batches.

The completion window shows a selectable **Run directory**. Use **Copy path**
(Alt+C) or select the path and press Ctrl+C. **Open folder** (Alt+O) uses
the system folder handler. If it cannot start, paste the path into your
file manager or use `cd "full path"` in a terminal. An optional desktop
setup for Ubuntu is `sudo apt-get install xdg-utils pcmanfm`. Use a
graphical session with an associated directory handler. The copy action
also works without a file manager.

When Snakemake explicitly detects output timestamps older than their
inputs because of clock skew, Quick Start saves `quickstart.clock-1.log`,
waits three seconds, rechecks input hashes and retries once using
`--rerun-incomplete`. The run directory stays the same. For persistent
clock errors check time synchronization on Windows and WSL before starting
a new job. Read `quickstart.log` and `manifest.json` for the outcome.
Timestamp checks remain enabled.

### 4.2 A remote server, through X11 forwarding

This is the least effort when your own computer runs an X server, and nothing
has to be installed on the server. Log in with forwarding enabled:

```bash
ssh -Y user@server         # if -Y is refused, try -X
cd ~/.local/opt/psiFinder
./psiFinder
```

Your own computer needs an X server: Linux already has one, macOS uses XQuartz,
Windows uses WSLg, VcXsrv or Xming. Verify that forwarding is active with
`echo $DISPLAY`; an empty result means it is not.

Do not set `DISPLAY` by hand on the server. `ssh -Y` creates the tunnel and sets
the variable itself, and the value it chooses looks like `localhost:10.0`. The
value `:0` means something entirely different: the screen physically attached to
the server. Exporting `:0` therefore never reaches VcXsrv or Xming on your own
computer, and produces one of these two instead:

```text
Authorization required, but no authorization protocol specified
qt.qpa.xcb: could not connect to display :0
```

If `echo $DISPLAY` is still empty right after `ssh -Y`, forwarding was never
established and no `export` can substitute for it. The server then needs two
things from its administrator: `X11Forwarding yes` in `/etc/ssh/sshd_config`,
and the `xauth` command, which comes from `xorg-x11-xauth` on the RHEL family and
`xauth` on the Debian family. Without `xauth` the server cannot hand out the
cookie, so `ssh -Y` leaves `DISPLAY` empty without reporting an error.

The `-Y` on the ssh command line is the one part that cannot be automated from
inside the bundle, because the tunnel has to exist before psiFinder starts. What
the launcher does handle by itself is finding a display that is already reachable
even though `DISPLAY` is unset. Before giving up it tries, in order, the Windows
host across the WSL2 default gateway, the address from `/etc/resolv.conf`, the
local X socket `/tmp/.X11-unix/X0`, and `127.0.0.1:0.0`. Each candidate is first
checked for an open port 6000, then confirmed with a real connection through Qt
or, if Qt times out, through xdpyinfo, so a candidate is only used when the display truly
accepts it. This is what makes the common case work with no setup: start VcXsrv
or Xming on Windows, run `./psiFinder` from WSL, and the window appears.

With VcXsrv, tick "Disable access control" in XLaunch and allow it through the
Windows firewall. Without those two the server is running but refuses the
connection, which looks the same as having no server at all.

To see what the launcher finds, without starting the interface:

```bash
./psiFinder --display-check
```

It prints the display it would use and why, or the list of candidates it tried.
It also classifies the current `DISPLAY` as local, forwarded or remote, reports
whether this login holds an X authority cookie, and, when the display does not
work, says whether nothing was listening or an X server answered and refused the
connection.

A `DISPLAY` inherited from the session is verified with a short handshake rather
than trusted, because setting the variable is easy and does not create a display.
When it turns out to be unusable the launcher explains why and, unless the search
is disabled, still looks for a display that does work. `PSIFINDER_TRUST_DISPLAY=1`
skips the check and uses `DISPLAY` as is; `PSIFINDER_NO_DISPLAY_SCAN=1` skips the
search for other displays.

The launcher stops if every candidate is unreachable, refuses access or times
out. A timeout is reported as unknown. If the check itself fails for an
unrelated reason, the launcher says the result was inconclusive and starts on the
session's `DISPLAY` anyway, on the grounds that a working forwarded display must
never be turned away by a failed test. Should that ever go wrong on a particular
host, `PSIFINDER_TRUST_DISPLAY=1 ./psiFinder` bypasses the check completely.

One more thing is adjusted for a forwarded display. The xcb platform plugin
normally loads an OpenGL integration and asks GLX for a framebuffer config; over
X11 forwarding there is usually no GLX capable of serving it, and Qt prints a
`qt.glx: qglx_findConfig` warning for every attempt. The launcher asks the
display first, using `glxinfo` or `xdpyinfo` when either is installed and the
kind of display otherwise, and skips that integration only when GLX cannot serve
it. Hardware acceleration is therefore kept wherever it actually works. Set
`PSIFINDER_KEEP_GL=1` to load the integration regardless, and see section 6.4.

### 4.3 No display at all, run the pipeline directly

This is the recommended route on a compute server. No display, no forwarding,
and the job survives a dropped connection. See section 5.2.

Running `./psiFinder` without a display does not crash. It searches for a
reachable X server first, and only when nothing answers does it print both
options above and exit.

Launcher switches:

| Switch | Purpose |
| --- | --- |
| `./psiFinder` | start on whatever display is available, searching if `DISPLAY` is unset |
| `./psiFinder --display-check` | report the display that would be used, then stop |
| `./psiFinder --offscreen` | render with no display at all, for scripted checks |
| `./psiFinder --minimal` | smallest platform plugin, for diagnostics |
| `./psiFinder --launcher-help` | show the switch list |
| `PSIFINDER_QPA=<plugin>` | environment variable that forces a Qt platform plugin |
| `PSIFINDER_NO_DISPLAY_SCAN=1` | environment variable that disables the display search |
| `PSIFINDER_TRUST_DISPLAY=1` | environment variable that uses `DISPLAY` without checking it first |
| `PSIFINDER_KEEP_GL=1` | environment variable that keeps the Qt OpenGL integration even when GLX looks unusable |

---

## 5. First configuration and analysis

### 5.1 Install the analysis environment before using the interface

Use a Linux x86_64 Conda installation. If you already have one, run
`source "$(conda info --base)/etc/profile.d/conda.sh"` and skip the bootstrap
block. Otherwise the following commands bootstrap open-source Conda from
conda-forge. Use an empty destination. Review downloads and package plans
according to your institution's software policy. No Miniconda installation,
license acceptance, shell initialization or global channel change is required.

```bash
mkdir -p "$HOME/.local/share/psiFinder/bootstrap"
cd "$HOME/.local/share/psiFinder/bootstrap"
curl -fLsS --retry 3 https://micro.mamba.pm/api/micromamba/linux-64/latest -o micromamba.tar.bz2
tar -xjf micromamba.tar.bz2 bin/micromamba
MAMBA_ROOT_PREFIX="$PWD/mamba" bin/micromamba create --no-rc -p "$PWD/conda" \
    --override-channels -c conda-forge conda python=3.12
source "$PWD/conda/etc/profile.d/conda.sh"
```

Create the local analysis environment. Installation can take several minutes.
Keep the shell open. Review and confirm each Conda package plan yourself.

```bash
cd "$HOME/.local/opt/psiFinder"
bash script/shell/0_configuration.sh --install
conda activate "$HOME/.local/share/psiFinder/analysis-env"
bash script/shell/0_configuration.sh --check-local
```

For online pseUfun, install the additional dependencies and perform the
complete check. If upgrading an existing installation, repeat this step to
add mouse annotation support. The two Bioconductor annotation packages
(org.Hs.eg.db and org.Mm.eg.db) need a working network during installation. If your site mirrors Bioconductor, set BIOCONDUCTOR_MIRROR
to its base URL. A mirror must serve the version requested by Bioconda.

```bash
bash script/shell/0_configuration.sh --install-online
bash script/shell/0_configuration.sh --check
```

Both installation commands retry temporary download errors up to twice,
after 3 seconds and 6 seconds. Review each new package plan when prompted.
Conda can reuse packages already downloaded. No plan is accepted automatically.

During `--install-online`, psiFinder uses a temporary HTTP/1.1 preference for
curl downloads when no user curl configuration is detected. This avoids
HTTP/2 stream resets without changing system settings or certificate checks.
If Bioconda reports a transient curl failure while downloading org.Hs.eg.db
or org.Mm.eg.db and Conda confirms that rollback completed, the installer
can offer a fresh plan within the same three-attempt limit. For example,
a curl 92 stream reset followed by completed rollback qualifies.

If all attempts fail, check your connection, proxy and mirror, then rerun
`bash script/shell/0_configuration.sh --install-online` from the installation
directory with Conda loaded. Keep TLS verification enabled. Cancellation,
certificate and checksum errors, disk failures, incomplete rollback and
other transaction errors require investigation before retrying.
Run `bash script/shell/0_configuration.sh --check` to confirm the result.

Both install commands repair an existing dedicated environment. They never
delete an unrecognized directory. If you decline a plan or a check fails,
read the terminal diagnostics before proceeding. CHECK in the interface runs
the full read-only check. It reports missing online dependencies separately.
A local PASS permits local work. CHECK never sends genes to external services.
Online enrichment itself sends queries to third-party services.

In each new terminal source the same conda.sh and activate the environment
before starting analysis. With the bootstrap above, use

```bash
source "$HOME/.local/share/psiFinder/bootstrap/conda/etc/profile.d/conda.sh"
conda activate "$HOME/.local/share/psiFinder/analysis-env"
cd "$HOME/.local/opt/psiFinder"
./psiFinder
```

The launcher locates the dedicated environment for desktop sessions with no
active Conda environment. Run the launcher instead of executing psiFinder-bin
directly. Logs and parameters are stored under the installation root.

### 5.2 Using the command line

```bash
cd ~/.local/opt/psiFinder

# read-only diagnostics, equivalent to CHECK in the interface
bash script/shell/0_configuration.sh
```

The full workflow is driven by `snakemake/psiFinder.sh`, which needs a
`quickstart_config.yml`. Two details matter, or the run is wasted:

- `-i` and `-t` take a **sample prefix** such as `A1` or `A2`, not a file path.
- Set se_input and se_treat to the original read files. Relative paths resolve
  from the configuration directory. FASTA placeholder qualities are never trimmed.

Keys may appear in any order. Use positive barcode lengths at either end.
Each run saves source.yml, quickstart_config.yml, input hashes, logs and a
manifest in runs/quick-*/. Use the configuration saved in a run directory
to reproduce the request. The raw input hashes in manifest.json identify
the libraries used. Keep source data available when replaying a request.
Here is an example configuration.

```yaml
group: "Mammal"
genome: "Homo_sapiens"
assembly: "hg38"
analysis_mode: "recommended"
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
```

Save this as quickstart_config.yml in the installation root. The complete
workflow supports Homo_sapiens hg38 only. Use matching FASTA and annotations.
Choose **one** of the following commands. Each prepares reads and runs the
workflow once. The legacy cp_unzip.sh wrapper already launches a full job.

```bash
cd ~/.local/opt/psiFinder

bash snakemake/psiFinder.sh -i A1 -t A2 -c quickstart_config.yml
```

Results appear under `runs/quick-*/snakemake/output/`, in directories named after the
analysis type and the `A1_versus_A2` comparison.

Alternatively, for long jobs, detach so a dropped connection does not stop the run:

```bash
nohup bash snakemake/psiFinder.sh -i A1 -t A2 \
      -c quickstart_config.yml > psiFinder.out 2>&1 &
tail -f psiFinder.out
```

`tmux`, `screen` or a batch scheduler work equally well.

The standalone analysis scripts in `script/shell/` print usage and stop
without running an analysis when called without arguments (nonzero status).
Use `-h` or `--help` for help (status 0). This applies to analysis commands,
including the wrappers below. The environment check, data downloader and
sourced helper files have their own behavior.

For `2.1_STAR_align.sh`, pass `-a THREADS -b INDEX -d CONTROL -e TREATED -f OUTPUT_DIR`.
Use separate sample names before `.fastq`, `.fq`, `.fasta` or `.fa` (optional `.gz`).
Extensions are case-insensitive. Equal stems, even across directories or with
different capitalization, are rejected. Each sample keeps its original stem.
The command verifies both sorted and transcriptome BAMs for both samples
before publishing the results. A failed run may leave results of an earlier
successful run in place. Always check the exit status.

Use `ann.sh` for total RNA model training and `ann_predict_totalRNA.sh`
to apply a trained model. This release does not provide a separate poly(A)
ANN trainer. The former development script was removed because it required
an undeclared intermediate and invoked the total RNA trainer.

| Script | Purpose |
| --- | --- |
| `0_configuration.sh` | read-only check and optional dedicated environment setup |
| `1_QC_SE.sh` / `1_QC_PE.sh` | quality control for single-end / paired-end data |
| `2.0_STAR_index.sh` / `2.1_STAR_align.sh` | build the index / align |
| `3.0_psiFinder.sh` | Psi site identification |
| `3.1_psiFinder_roc.sh` | ROC evaluation |
| `4_psiAnnotator.sh` | site annotation |
| `5_psiACAscan.sh` | ACA box scan |
| `snoTarDuplex.sh` | RNAplot secondary structure only. Supply -s FILE (sequence and dot-bracket on separate lines), -p PREFIX and -o DIR. For a predicted interaction use section 10. |
| `metagene.sh`, `findMotif.sh`, `pseudiff.sh` and others | downstream analysis and plots |

---

#### Standalone analysis settings

The analysis dialogs save UTF-8 JSON in the existing configuration *.txt files.
Each file has a version, a module name and named fields. Unambiguous legacy
configurations can still be opened. Re-enter values when an older file has
ambiguous unquoted spaces. Quick Start continues to use YAML. For fields
containing comma-separated file lists, keep commas out of individual filenames.

Standalone Cutadapt accepts any mix of .fq, .fastq, .fq.gz and .fastq.gz.
Use distinct control and treatment basenames. RTsTracks looks for a matching
BED12 next to the FASTA (e.g. sample.fa and sample.bed12). For hg38.fa it can
fall back to the bundled human annotation. Check the reference, BAMs and BED12
use the same assembly. Coordinate checks cannot prove assembly identity.

For a BAM-based rtsTracks plot, supply exactly one tab-separated genomic
region per file. Use BED coordinates and put + or - in column 6. Split
multiple regions into separate requests with different output prefixes.

After an rtsTracks job ends, the progress window closes before the result
dialog appears. Dismiss the dialog to return to the corresponding start button.

#### rtsTracks coordinates

BED starts are zero-based and ends are exclusive. Supply one 1-based
relative highlight measured from the 5' end of the plotted window in the
first two commands. For a genomic base G (1-based) in [start,end), use
G - start on the plus strand and end - G + 1 on the minus strand. The BED
evidence command adds 15 nt on both sides, so add 15 to this position.
A single base always lies at position 16 in that 31 nt window. For the
last two commands use genomic coordinates. Notice the argument order.

```bash
# 18S.bed contains chr21 8209631 8211499 18S 0 + (tab-separated).
# site.bed contains chr21 8209663 8209664 SSU34 0 + (tab-separated).
# Start with a writable output directory and files from the same assembly.
bash script/shell/stoprate_plot_psiFinder.sh 18S.bed hg38.fa treat.bam input.bam results/BAM 33
bash script/shell/stoprate_plot_bedtools.sh site.bed evidence.bed results/BED 16
bash script/shell/stoprate_plot_abs.sh chr21 8209631 8211499 + evidence.bed results SSU 8209664
bash script/shell/stoprate_plot_rrna.sh chr21 8209631 8211499 + known_evidence.bed SSUref results 8209664
```

All four commands refer to genomic base 8,209,664. The evidence files
carry 39 psiFinder columns, optionally followed by a label. Use a BED6
file only to define the interval. Choose a base with measured signal.

#### Model exports and reference comparisons

ROC requires both a reference-matching candidate (class 1) and a control
candidate (class 0) after the rRNA and signal filters. A control is absent
from the reference list. This does not prove a site is unmodified. A
single-class input stops before plotting and reports both counts. Use a
new prefix for every run so earlier plots cannot be mistaken for new ones.
Reference-match logs give the actual reference name, number of chromosomes,
matched unique stranded coordinates and reference denominator. Comparing
chr21 rRNA candidates with the broader hg38 list cannot estimate genome-wide
sensitivity. For SVM training and prediction, total_prediction includes
every scored candidate. The psi_prediction export requires P(psi) >= 0.5
and foldChange > 2. Earlier standalone SVM prediction totals already
excluded rows at or below this effect cutoff.

SVM training writes *_tuning.tsv with the cross-validation errors. On a flat
grid the tuning plot shows individual cost/gamma combinations and the pair
selected by tune(). A tied grid does not by itself establish predictive power.
Review the evaluation files before applying the model.

If no annotated sites remain, psiAnnotator writes an empty BED and tables
with headers. Quick Start records annotation_status as NO_RESULTS in the
manifest and retains its empty result files. A requested MetaGene PDF in
such a run contains a status message. No target inference is made. Use a
fresh output directory for each standalone run.

PUSscan splits rows 80/20 with seed 42 before fitting the 4-mer vocabulary.
The model saved to disk uses the training split only. The _model_metadata.json
and _heldout.tsv sidecars record versions, row counts, held-out sequences and
predictions. Store these files alongside the model and protect them as input data.
The bundled model uses the original learned vocabulary and probabilities,
serialized with scikit-learn 1.10.0. Load only trusted pickle files. Prediction
accepts an annotation TXT with extendSeq_20nt or a table with Y_extendSeq_20nt.
The 41-base window must have T, U or Y at position 21. Other rows remain
in the table as Not_scored. Training accepts either of the same sequence
columns, requires a nonempty class label and rejects invalid windows.
Both routes uppercase the bases and mask position 21 as Y. If both columns
are present, Y_extendSeq_20nt takes precedence.

For findMotif, pair the site BED with the corresponding psiAnnotator
*_add_seq_group_uniq.txt table (name, gene_feature, gene_biotype, extendSeq).
The search needs at least 30 eligible sequences after filtering and
deduplication. See motif_input.tsv for the count, threshold, seed and
status. INSUFFICIENT_INPUT stops before HOMER with exit code 2.
A completed search with no qualifying motifs exports tables without a logo PDF.
For each plotted motif with at least three distinct annotated mRNA
sequences, findMotif also requests standard and normalized MetaGene plots
in recommended mode. This step uses the downloaded hg38 FASTA and GENCODE
v32 GTF in `snakemake/script/metagene/`. It keeps the full transcripts
with matching exons in a temporary file. Wait for the plots to finish.
If an mRNA plot fails, inspect the reported reference or `*_metagene.log`.
The command reports an error and retains the motif tables and primary plots.
The supported HOMER Perl background samplers use seed 42 by default.
To choose a different seed, set PSIFINDER_MOTIF_SEED to a decimal integer
from 0 to 2147483647 before launching the application or script. Keep the
input BED, genome build, HOMER and Perl versions fixed when comparing runs.
Each region's sampling.tsv records the seed, sampler invocations, options
and SHA-256 hashes of target.fa and background.fa. Verify these hashes
before comparing results. Changing tool versions can affect output.
Each findMotif job prepares its own temporary HOMER background under its
output directory. Allow space for each concurrent job. If HOMER fails or
the sequence counts or background files are invalid, the analysis stops.
Check the indicated log and rerun. Do not interpret a failed run as a
negative result.
For rtsTracks use a 39-column psiFinder evidence BED, optionally with a final
label. A BED6 reference lacks stop counts and rates.

The Position (1-based) box in the Relative position tab is editable. Its
default of 16 is for a single-site BED input. Enter 33 for the BAM example
above and adjust the value for other intervals.

Both relative commands write four tables below the output prefix. Rows use
positions 1 through the window length in transcript direction. The first
base of a minus-strand window is at its higher genomic coordinate and is
shown on the right. The dotted line and the sequence marker Y identify the
same highlighted position when the input contains this marker. Long windows
use numbered ticks and identify the highlighted base. BAM plots read the
full reference interval. BED plots use observed bases and their aligned
sequence contexts. N denotes an unknown base. Positions without an evidence
row have zero profile values and NA in extendSeq.

The pre-stop and post-stop panels show fold changes. Stop ratio uses
treatStopRatio and ctrlStopRatio (columns 31 and 32). Stop RPM uses
treatStopRPM and ctrlStopRPM (columns 15 and 20). The optional 40th label
does not enter these calculations. The extended BED and intersection files
use the output prefix so the original evidence files remain untouched.

## 6. Troubleshooting

### 6.1 Any `version 'GLIBC_x.y' not found` message

The release carries its own C library under `lib/runtime/`, and the launcher
chooses between it and the host copy on every start. A GLIBC message therefore
means the automatic choice was bypassed rather than that the host is too old.
Ask the launcher what it sees:

```bash
cd ~/.local/opt/psiFinder
./psiFinder --runtime-check
```

If it reports that the bundled runtime is present, force it and start again:

```bash
PSIFINDER_RUNTIME=bundled ./psiFinder
```

If it reports the bundled runtime as absent, the copy of the release is
incomplete; extracting the published archive again is the reliable fix.

### 6.2 The interface still refuses to start

Run the runtime helper. It reports which C library would be used, restores
anything a previous repair set aside, and only changes files when the interface
cannot start in any mode:

```bash
cd ~/.local/opt/psiFinder
bash fix_runtime_compat.sh          # add -n to report without changing anything
```

Files it sets aside are kept in `lib/.disabled`, so every change is reversible.
No analysis script, binary or annotation file is touched, so results cannot
change.

As a last resort, on a host where no prebuilt combination works, rebuild the
interface from the bundled sources:

```bash
bash build_on_host.sh -s src -b .
```

This uses Qt 5.15 through Conda. Prepare Conda as in section 5.1 first.

Options:

```bash
bash build_on_host.sh -s <source dir> -b <bundle dir> [-e <conda env>] [-j <jobs>]
```

### 6.3 `could not connect to display` or `Authorization required`

Run `./psiFinder --display-check` first. It reports which display was tried and
distinguishes the two cases, which need different fixes.

`no X server is listening at that address`. Nothing is there. On a server this
almost always means `DISPLAY` was set by hand. `:0` is the screen of the server
itself, not the X server on your own computer, so starting VcXsrv or Xming does
not make `:0` work. Clear the variable and let ssh set it:

```bash
unset DISPLAY
exit                       # leave the session
ssh -Y user@server         # reconnect with forwarding
echo $DISPLAY              # expect localhost:10.0, never :0
cd ~/.local/opt/psiFinder && ./psiFinder
```

If the address already looked like `localhost:10.0`, forwarding existed but the
tunnel is gone: the X server on your own computer was closed, or the variable was
carried into a session that has no tunnel of its own, which is what happens inside
`screen`, `tmux` and `nohup`. Start psiFinder in the forwarded login itself.

`an X server is there but this login is not authorised on it`. Something answered
and rejected the connection, reported as `Authorization required, but no
authorization protocol specified`. Either the display belongs to another user's
session on that machine, or the X server on your own computer still has access
control switched on. With VcXsrv or Xming, tick "Disable access control" in
XLaunch and allow the program through the Windows firewall. For a forwarded
display, check that this login has a cookie:

```bash
xauth list                 # empty output means no cookie for this session
```

An empty list means `ssh -Y` did not manage to install one; see the `xauth`
prerequisite in section 4.2.

`the probe itself failed, so the display may still work`. The check could not
reach a verdict, so it is ignored and the interface is started on the session's
`DISPLAY` regardless. If the interface then fails to open a window, the message
Qt prints is the authoritative one; treat it as one of the two cases above. To
leave the check out of the picture entirely:

```bash
PSIFINDER_TRUST_DISPLAY=1 ./psiFinder
```

In all of these cases the command-line route in section 4.3 needs no display at
all and is the recommended way to run the analysis on a compute server.

### 6.4 `qt.glx: qglx_findConfig` warnings on startup

Two or more lines like this, followed by a window that opens normally:

```
qt.glx: qglx_findConfig: Failed to finding matching FBConfig for QSurfaceFormat(...)
```

They are harmless. Qt asked GLX for a framebuffer config, found none, and fell
back to software painting; every widget in psiFinder draws correctly that way.
The usual cause is X11 forwarding, where the connection carries no usable GLX.

Recent bundles avoid the warning by not loading the OpenGL integration when the
display cannot serve it. `./psiFinder --display-check` prints an `OpenGL` line
saying which decision was taken. If a host needs the integration anyway:

```bash
PSIFINDER_KEEP_GL=1 ./psiFinder
```

The one feature that uses OpenGL directly is the optional OpenGL renderer in the
SVG viewer, under its Renderer menu. The viewer opens with the Native renderer,
which needs no OpenGL, and on a host without working GLX the OpenGL entry was
never usable in the first place.

The launcher allows 12 seconds for Qt to connect. On timeout it tries
`xdpyinfo` (if installed) for up to 8 seconds using the same display and
X authority. A successful X11 reply with at least one screen lets the
application start. `--display-check` identifies the successful check.
This verifies the X connection only. If that check is unavailable or
fails, Qt gets one more attempt with a 60-second limit. If both Qt attempts
time out without a confirmed X connection, the result is unknown and
the launcher exits with status 1. Retry when the host responds, or use
`PSIFINDER_DISPLAY_TIMEOUT=90 ./psiFinder --display-check` and then
`PSIFINDER_DISPLAY_TIMEOUT=90 ./psiFinder`. This optional setting accepts
1 to 300 whole seconds per attempt. An explicit access refusal still
requires a valid X login.

On small screens the main window can be resized. Scroll the tab strip or
the active form if its content exceeds the available area.

### 6.5 The reference data download was interrupted

Re-run the command below. A serial download retries transient errors using the saved byte offset (section 3). The downloader checks finished files and resumes
partial .gz.part downloads where supported. Use -f to discard partial downloads
and fetch fresh copies. Use one downloader at a time (flock from util-linux).

```bash
bash script/shell/download_reference_data.sh
```

### 6.6 The interface starts but a script reports missing tools

Click **CHECK** in the interface, or run
`bash script/shell/0_configuration.sh` on the command line.

### 6.7 The interface starts but buttons cannot find the scripts

The launcher sets the bundle root for `script/`, `config/` and `snakemake/`, so `psiFinder-bin` has to sit beside those
directories. Copying `psiFinder-bin` somewhere on its own breaks this. Copy the
whole directory instead, or install with `install.sh`. Confirm the layout:

```bash
cd ~/.local/opt/psiFinder
ls -d psiFinder-bin script config snakemake
```

---

## 7. Minimal working sequence

On a fresh Ubuntu 24.04 system, run section 0 first. Then, from the directory
containing the release and SHA256SUMS.txt, run these commands in order.

```bash
sha256sum -c SHA256SUMS.txt
tar -xzf psiFinder-latest-linux-x86_64.tar.gz
cd psiFinder-latest
bash install.sh -y -s
export PATH="$HOME/.local/bin:$PATH"
```

Complete the Conda bootstrap in section 5.1 if needed. With Conda loaded,
run the following for a local analysis, stopping if any command fails.

```bash
cd "$HOME/.local/opt/psiFinder"
bash script/shell/0_configuration.sh --install
conda activate "$HOME/.local/share/psiFinder/analysis-env"
bash script/shell/0_configuration.sh --check-local
bash script/shell/download_reference_data.sh
./psiFinder --runtime-check
./psiFinder
```

For online enrichment add the two online commands in section 5.1. On a
headless server omit the final GUI launch. Save quickstart_config.yml as in
section 5.2, replace the example paths with your actual files and run

```bash
bash snakemake/psiFinder.sh -i A1 -t A2 -c quickstart_config.yml
```

---

## 8. Uninstall

Back up your results and reference files before running these commands.
For a custom installation replace the first path with the exact directory
you installed into, for example `"$HOME/Science Apps/psiFinder"`.

```bash
rm -rf ~/.local/opt/psiFinder
rm -f ~/.local/bin/psiFinder
rm -f ~/.local/share/applications/psiFinder.desktop
# Refresh the desktop cache only where desktop-file-utils is available.
if command -v update-desktop-database >/dev/null 2>&1; then
    update-desktop-database "$HOME/.local/share/applications"
fi
```

The reference files, configuration and results live inside
the installation directory. The dedicated Conda environment is separate.
Remove it with `conda env remove -p "$HOME/.local/share/psiFinder/analysis-env"`
only if you no longer need it.

## 9. Analysis options

New tasks in Quick Start, psiAnnotator, psiACAscan, MetaGene, CodonPre and pseUdiff use
**Recommended** by default. Select **Paper reproduction** to run the
historical rules. Choose the mode before editing thresholds. Older forms
keep their saved thresholds. Quick Start files without analysis_mode use
historical behavior.

### Transcript selection in MetaGene and CodonPre

Both modes now check transcript length and the six segment endpoints
as positive integers. A gene symbol beginning with NA, such as NASP,
is retained when the intervals are complete. Regenerate previous distance
and codon tables to include these sites. This correction can change older
Paper reproduction results without changing the transcript selection rule.

MetaGene and CodonPre select whole transcripts that overlap the stranded
sites in recommended mode. They retain distant exons and coding intervals
before computing transcript lengths. Sorting uses bounded buffers with
temporary disk space next to the BED. Historical mode retains all transcripts
on each requested chromosome and sorts one chromosome at a time with bedtools
to preserve its original ordering of coordinate ties. Memory use in that
mode depends on the largest selected chromosome. Allow writable temporary
space beside the input and wait for completion.

Recommended mode selects one eligible overlapping transcript per chromosome,
1-based site coordinate, strand and gene ID. It prefers the longest spliced
transcript (sum of exon lengths including UTRs). Ties use the first transcript
ID in byte order. Distinct overlapping genes can each contribute a record.
The intermediate table adds strand, gene_id, transcript_length and feature.
If only a legacy distance table is available, the R tools use gene name
and an unspecified strand. Regenerate from BED and GTF for complete keys.

CodonPre uses the coding frame of the selected transcript, in transcript
direction, including codons split across exons. A UTR site is not reassigned
to another isoform. Incomplete or unframed codons are skipped with a count.
The site table reports positions 1 to 3. As before, the summary and plot
only include codon and position groups seen more than once.
Keep separate copies of the input
BED for each mode because the scripts write results next to that file.

START is disabled until the current task and its result dialog close.
MetaGene and CodonPre share intermediate files for the same BED prefix.
A second writer for that prefix is rejected, including from another window
or shell. The empty .psiFinder-transcript.lock file can stay beside the
BED. Its presence alone does not mean a task is running. Do not delete it
while a job is active. Use different BED prefixes for parallel analyses.

```bash
bash script/shell/metagene.sh -i "$sites" -g "$genome" -a "$gtf" -A "$annotation_bed6" -M recommended
bash script/shell/codon_preference.sh -i "$sites" -g "$genome" -a "$gtf" -A "$annotation_bed6" -M recommended
```

Use -M historical for comparisons with previous runs. Paper reproduction
retains the first candidate per coordinate in annotation order, the original
MetaGene filter across all selected transcript IDs and the original mRNA
offset and contiguous codon window. This can produce extra MetaGene rows
and different codons. Older saved forms without a mode open in Paper
reproduction. Quick Start passes analysis_mode to its MetaGene step.

### Differential analysis and representative sites

| Setting | Recommended | Paper reproduction |
|---|---|---|
| Command or YAML value | recommended | historical |
| Representative grouping | Complete extendSeq, including Y and both flanks | Sequence after Y |
| Signal | stopRatioFC | foldChange |
| Missing rows | NA, with stage-only and insufficient records listed separately | Zero fill |
| Replicates | At least two valid samples per group by default | Historical fold filter |
| Default cutoff | BH-adjusted P < 0.05 | Nominal P < 0.01 |
| Default effect filter | Absolute log2 fold change > 1 | Absolute log2 fold change > 1 |

Each input file represents one biological replicate. Keep BED or TXT
consistent across the comparison. The differential model compares group 2
with group 1 at each stranded interval and full sequence. BH adjustment
precedes representative selection and the optional minimum fold filter.
A shared sequence can map to several genes. Use the group_members,
representatives and loci tables to check ambiguous assignments. The model
compares RT-stop signals. Zero filling can inflate stage-specific effects.

For command line use, set the file variables below to your own inputs.
Use comma-separated paths for each group. The final three arguments of
pseudiff.sh select the mode, minimum replicates per group and minimum
reported coverage in both libraries. The default coverage setting of 0
disables the extra threshold. Recommended mode still excludes zero coverage.
The two modes use separate output directories when supplied explicitly.
Keep standalone annotation and scan inputs in separate directories for
each run. Both scripts write beside their inputs.

```bash
bash script/shell/pseudiff.sh Day0 Day4 "$group1" "$group2" 1 -1 0.05 0 "$out" recommended 2 0
bash script/shell/pseudiff.sh Day0 Day4 "$group1" "$group2" 1 -1 0.01 0 "$out" historical 2 0
bash script/shell/4_psiAnnotator.sh "$sites" "$annotation_bed6" recommended
bash script/shell/5_psiACAscan.sh "$sites" "$sites_anno" "$guides" recommended
```

Differential analysis requires the R packages data.table, limma, statmod,
optparse and openxlsx in addition to the annotation dependencies. Large
XLSX tables use Python 3. Check the analysis, design, observations and
thresholds TSV files for the settings used in each run.

### MIscan output

A new MIscan dialog starts with a score threshold of 140, an energy
threshold of -10 kcal/mol, a scaling factor of 4 and strict seed pairing
off. Enter a different threshold for analyses that specify one. Loading a
configuration restores its saved values, including explicit zeros. Older
versions could save all three numbers as zero. The dialog warns about this
combination so you can review the values before starting.

Provide tab-separated BED sites with a genomic strand (`+` or `-`) in
column 6. MIscan verifies each target against the stranded window BED
and the FASTA identifier reported by miRanda.

In `*_miRNAtarget.txt`, `Seq1` is the miRNA identifier without the FASTA
prefix. `Strand` (column 7) is the genomic strand of the target site.
The appended `scan_index` (column 11) preserves the numeric scan order
that miRanda 3.3a labels Strand in the raw `*_miRNAtarget.out` file.
The first ten columns retain their original positions. A successful
scan with no hits produces a table containing only the header.
Rerun MIscan on older results if their Strand column contains numbers.

### Output checks for MIscan and Get All

Use a writable output directory with room for the new results alongside any
previous files. MIscan and Get All synchronize and check staged files before
replacing existing results. MIscan compares the expected scans and raw hits
with the table. Get All checks the engine count, BED rows and filtered subset.
A valid run can have zero hits. A truncated file, failed synchronization or
inconsistent result stops the job. Inspect the error, check free space and
storage health, then rerun. If the error mentions a recovery directory,
check the previous files there before deleting it. Wait for completion before
opening results. Each file is replaced individually.

### Motif counts and plots

The score lnP is the natural logarithm of the scanner P value. More
negative values indicate smaller P values. It replaces the confusing
labels negLg(pval), negLg_pval and Negative log(p-value). The original
thresholds and test calculations are unchanged.

- testTargetCount / testTargetTotal and testBackgroundCount /
  testBackgroundTotal are the original scanner test counts. They replace
  distTargetMotifNum / targetMotifNum and distBackgroundMotifNum /
  backgroundMotifNum in position-specific output. testPercentage and
  testFoldChange refer to this test. A scanner count is an aggregate, so
  there may be no list of individual IDs that adds up to that number.
- observedTargetIDs is the number of distinct matching sequence IDs for
  each motif, direction and distance. Sum inObservedCount in its detail
  rows to reproduce it. A repeated sequence ID counts once per distance.
  The separate all-position scan provides positionsInAllHits and
  multiPositionIDs. NA means that search did not provide full coverage.
- The workbook marks one row per distinct annotated extendSeq with
  inPlotCount=1. These rows define annotatedSequences, the gene biotype
  pie chart and the input to the mRNA subset. Figures report this count,
  the matched ID count and the scanner fraction separately. When a word
  occurs more than once, the reported offset determines the modified base.

For example, 274 IDs can match one position even when the scanner reports
a test count of 255/274. Use the scanner fraction to interpret lnP and
the flagged details to reproduce descriptive counts.

The motif tables retain results that do not qualify for a plot. A motif
must cover position 11 of the 21-base sequence, have a U frequency above
0.7 there and have more than 15 annotated sequences after deduplication.
A skipped plot message describes the reason. Check the job exit status
and log separately for an analysis failure.

## 10. View snoRNA-target predictions

Open **Tools > SnoTar**. Choose a raw psiACAscan *_fa.out file or its
*_pseudoU.csv or *_pseudoU_high_confidence.csv export. Browse records in
file order with Previous and Next. The diagram uses the reported pairing
and Modified Score. Export one diagram with Save as PDF or Save as PNG,
or choose Batch PDF for all valid records. Exports go beside the input.
Repeating an export can replace a file of the same name.

psiACAscan retains its raw predictions in both modes. For high-confidence
pairs the recommended mode counts each full target sequence and ACA_id
once. Historical mode keeps individual rows. The pair_members,
sequence_pairs and pair_counts tables distinguish rows, pairs and targets.
The high-confidence TXT is tab-delimited, with internal tabs and line breaks
replaced by spaces in this export. The main TXT retains multiline duplexes
for the viewer. Plots are checked with mutool before publication. The RNA
pie chart counts distinct target sequences with recognised classes. If no
such targets exist, the log explains why the chart was skipped. Reusing a
prefix replaces the previous results, including removing obsolete plots.


---

## Online pseUfun

Choose a fresh, writable Linux directory for each job. Use a filesystem
that supports hard links. Do not mix batches, species or engines in one
directory. For command-line jobs put the input files in that directory.
In the GUI use a new folder without existing input files of the same names.
The GUI stages all pasted sets with a final newline, saves them with the
results and writes a configuration only after a successful or partial run.
When importing a configuration, all referenced sets must be readable and
nonempty. A load error leaves the current form unchanged.

The directory is locked during analysis. If another run is active, wait for
it to finish. If an interrupted job left a lock, choose a new directory
for a new job. For a verified partial run use the recovery command below
with the original inputs and engine. Never resubmit a different batch there.
When an analysis fails, check **Show Details** and the status table, if
present, before starting a new run.

Enter a unique name for each
gene set and one identifier per line, without a header. For example, select
`hsapiens` and paste the following illustrative values if you want pathway
diagrams in addition to enrichment statistics.

```text
RPL3    0.40
RPL4   -0.42
RPL5    0.44
RPL6   -0.47
RPL7    0.49
RPL8   -0.51
RPL9    0.53
RPL10  -0.55
```

By default, pseUfun submits the set name, species and unique identifiers to g:Profiler
over HTTPS. It uses the annotated background, g:SCS correction and a 0.05
threshold. Numeric values stay local and affect only KEGG coloring. One
column produces enrichment tables and plots without pathway coloring.
For two columns, use exact gene symbols for the selected species, Entrez
Gene IDs or unversioned Ensembl gene IDs and finite numeric values. Use
`hsapiens` for human (hsa) or `mmusculus` for mouse (mmu). KEGG pathway
files are requested by pathway ID. Network access to g:Profiler and KEGG
is required for the corresponding outputs.

Read `*_pseUfun_status.csv` for the current run, including skipped sets or
pathways. A set without significant terms has no plots. GO and Reactome
panels are created only when those sources have significant terms.
For quantitative inputs with significant KEGG terms, `*_KEGG_mapping.csv`
records how identifiers were resolved and `*_KEGG_values.csv` lists the
values supplied to each pathway. Identical duplicate rows are collapsed.
Conflicting values, ambiguous or missing matches and non-unique Entrez
mappings are excluded from coloring. Check the mapping table before
interpreting diagrams. Each `*_pathview.pdf` contains the successfully
rendered diagrams only. Multi-set jobs also have a combined report in input
order. No pathway PDF is produced when no pathway can be rendered.

### Choosing the online enrichment method

Leave **KEGG only** unchecked for g:Profiler (g:SCS). If you cannot
connect to `biit.cs.ut.ee`, check the proxy, system time and CA trust.
A failed statistical request is recorded as FAILED. Retry it in an empty
directory. A network error does not mean there are no significant terms.

Choose **KEGG only (online, BH)** (Alt+K) to run a separate pathway
over-representation test. This mode uses the current KEGG REST API and
requires the online dependencies from section 5. It requests the species
catalog and gene-to-pathway links, then calculates enrichment locally.
The requests contain species or pathway identifiers only. Set names,
gene lists and values stay on your computer. To run it in a terminal
from the installation directory, place Guide.txt in an empty output
directory and use the following commands.

```bash
out="$HOME/psiFinder-KEGG"
mkdir -p "$out"
cp "$HOME/Downloads/Guide.txt" "$out/"
Rscript script/r/pseUfun.r -s hsapiens -f Guide.txt -o "$out" --engine kegg
cat "$out/Guide_pseUfun_status.csv"
```

The background consists of unique genes linked to at least one KEGG
pathway in the selected species. Exact, unique Entrez mappings within that
background enter the test. Check `*_KEGG_ORA_ids.csv` for exclusions.
The one-sided hypergeometric upper tail is adjusted by Benjamini–Hochberg
across all linked pathways for each set, including pathways with zero hits.
The threshold is adjusted P ≤ 0.05. The column `raw_p` holds unadjusted
probabilities and `p_value` holds BH-adjusted values. For each set,
`*_KEGG_ORA_all.csv` includes all tested pathways, `*_KEGG_ORA.csv` contains
significant results and `*_KEGG_ORA_sources.csv` records URLs, timestamps,
versions and source hashes. Up to ten significant pathways are considered
for quantitative diagrams. One-column input skips coloring.

Read `engine` and `correction` in the status file. Each method uses its
own background and correction. KEGG-only analysis has no GO or Reactome
results. Use separate directories. The application never switches methods
automatically. For diagram recovery, include the same `--engine kegg` flag
if it was used for the original job.

### Recovering missing KEGG diagrams

Temporary transport errors, HTTP 408, 425, 429, 500, 502, 503 and 504,
and incomplete responses are retried up to four times after the first
attempt. The usual delays are 2, 5, 12 and 25 seconds. A server may ask
for a longer pause. For long rate limits or certificate verification errors,
resolve the connection issue before retrying. Keep HTTPS verification enabled.

If the default request reports TLS EOF, check access to the actual API
from the same Linux shell as psiFinder. This public example submits three
human gene symbols and prints the HTTP status and certificate verification
result. A successful request should return HTTP 200 and verification code 0.

```bash
curl --silent --show-error --fail --max-time 60 -o /dev/null \
    -w 'HTTP %{http_code} TLS verify %{ssl_verify_result}\n' \
    -H 'Content-Type: application/json' \
    --data '{"organism":"hsapiens","query":["RPL3","RPL4","RPL5"]}' \
    https://biit.cs.ut.ee/gprofiler/api/gost/profile/
```

When the handshake fails, check the network, proxy routing and CA trust
inside WSL. A browser on the host can use a different route. Retry in a new
directory after connectivity returns. A completed KEGG-only run does not
validate the g:Profiler connection.

An OK status means every requested output was produced. NO_RESULTS means
there were no significant terms. A PARTIAL result requires checking the
per-set status and detail columns, even if the command exited successfully.
FAILED means a set failed, for example before statistics could be retrieved.
For missing statistics, run the affected set again in a fresh directory.

When a KEGG diagram cannot be retrieved or rendered, the log names the
affected pathway IDs. Choose Retry in the dialog or add --resume-pathways
to the original R command. For example, if the input was Guide.txt in
the directory $out, use the following command in the installation folder
with the analysis environment active.

```bash
Rscript script/r/pseUfun.r -s hsapiens -f Guide.txt -o "$out" --resume-pathways
```

Keep the original files, their order, species and *_pseUfun_retry.json
together in the output directory. This recovery option verifies the inputs
and previously saved results, requests only missing diagrams, and rebuilds
the affected pathway PDFs in order. It does not submit genes to g:Profiler
again or change the enrichment tables. The retry file is removed when all
pending diagrams are recovered. If inputs or outputs changed, start a new
job in a fresh directory. An unmapped identifier alone is not a download
failure and cannot be fixed by retrying.
