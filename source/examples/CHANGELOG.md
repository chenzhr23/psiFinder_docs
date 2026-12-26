# psiFinder changelog

## v1.0.0 — 2026-12-26

### Version identification

- Run `./psiFinder --version` or `./psiFinder -v` to print `psiFinder v1.0.0`.
  Both commands work without a graphical display.
- In the interface, choose **Help → About** for the psiFinder version.
  **Help → About Qt** identifies the separate Qt library. Earlier builds
  reported the Qt version in place of the psiFinder version.
- The version query skips graphical initialization. The runtime and display
  checks still load the Qt interface to verify the selected platform.

### Changes included from earlier development builds

- Added **Recommended** and **Paper reproduction** modes for analyses
  whose current and historical rules differ. See [INSTALL.md](INSTALL.md)
  for the affected modules, parameters and examples.
- Updated SnoTar interaction plots to use psiACAscan prediction records.
  Corrected rtsTracks base positions, strand handling, highlighted sites,
  track labels and stop RPM output.
- Added reference checks and resource-aware STAR indexing for hg38.
  Quick Start records input hashes and run settings for reproducibility.
- Improved installation diagnostics and recovery after interrupted
  annotation downloads. pseUfun supports g:Profiler and KEGG and can
  resume missing pathway diagrams without repeating enrichment.
- Improved small-screen layouts and dialog titles. Display checks distinguish
  timeouts from unavailable or unauthorized X servers. rtsTracks restores
  focus after completion and prevents repeated clicks from starting duplicate jobs.

### Reproducibility

The versioning update leaves the analysis scripts, workflow, reference data,
model files and analysis defaults unchanged from the preceding local build.
When reporting a run, record the psiFinder version, the SHA-256 of the
downloaded archive, the analysis mode and the reference data used. For
online enrichment, also record the service, database version when available
and query date.
