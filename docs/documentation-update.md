# Changes in this documentation update

This is a review list for the 13 December 2026 update. The existing analysis entry
points, scientific thresholds, binning methods, report code and saved results
are unchanged. The changes below can be reviewed or reverted file by file in Git.
No existing file was deleted.

## Documentation edited

| File | Added or changed | Removed or moved |
| --- | --- | --- |
| `README.md` | Lead with assemble/curate/expand; normal V2 command; preserve one-shot example; correct version and hosted-manual link | V2-as-experimental-footnote introduction; stale 1.226 runtime wording |
| `mkdocs.yml` | Put **Curate bins before expansion** in Getting started; add this review list under Reference | Separate top-level V2 addition |
| `docs/index.md` | Plain definitions, three-stage route and practical two-/three-day sequence | One-shot-only landing-page framing |
| `docs/installation.md` | Central CPU setup for QUAST, MetaBAT2, COMEbin, TaxVAMB and Kraken2/masking; CheckM sharing; complete config/diagnostics; V2 first run | Directory setup variables and detours to a second installer sequence |
| `docs/usage.md` | Curation run, supplied assembly, reuse, resume and refresh commands first | Existing one-shot commands moved under their own heading; retained |
| `docs/v2.md` | Three numbered hands-on stages; correct graph locations; generic sample paths | Duplicate installer/config fragments removed; detailed reuse/COMEbin/presets moved below the tutorial |
| `docs/secondary-binning.md` | Explain curation defaults and retained one-shot behavior separately | Duplicate binning installation, config-edit Python block and verification loop replaced by the central installation link |
| `docs/host-filtering.md` | Optional cleanup setup, rebuildable database requirements, eukaryotic-reference helper, provenance and future-run usage | Duplicated software installer and manual launcher fragment replaced by installation link |
| `docs/configuration.md` | Complete-template link, current tool usage and backup-preserving update command | Partial launcher fragment and assumption that setup variables are required |
| `docs/helpers.md` | Add expansion and Kraken2 database helpers; clarify which inputs/batch tools support which route | Existing helper commands retained and labeled |
| `docs/results.md` | Candidate-run layout and exact initial graph paths first | Existing one-shot layout retained |
| `docs/viewer.md` | Short curation controls guide first | Existing annotation/report controls retained and labeled one-shot |
| `docs/sharing.md` | Standalone curation HTML/TSV versus final FASTA ZIP explained | Existing one-shot ZIP instructions retained |
| `docs/resume.md` | V2 resume/refresh/import distinction first | Existing one-shot checkpoint instructions retained |
| `docs/backend.md` | Add candidate HTML refresh command | Existing one-shot report/ZIP refresh retained |
| `docs/reference.md` | Add the new/current entry points; identify one-shot flag tables | No existing flag tables removed |
| `docs/releases.md` | Describe this update and keep both runtime identifiers explicit | Stale statement that the manual only covers 1.226 |
| `CHANGES.md` | Record documentation/setup/helper changes | No historical entries removed |
| **New** `docs/documentation-update.md` | This file-by-file review list | No existing file deleted |

## Code and examples

| File | Change |
| --- | --- |
| **New** `helper_scripts/metahopper_kraken_db.py` | Collect agreeing eukaryotic calls from a completed run, or accept reviewed FASTAs; deduplicate tracked additions; verify original reference mappings and a new mixed Kraken2 version; preserve the source database |
| `helper_scripts/metahopper_config.py` | New configs include current tool launchers; explicit `--add-tools` fills missing launchers while preserving custom settings and a backup |
| `helper_scripts/metahopper_diagnostics.py` | Opt-in `--v2` adds QUAST/binner interfaces and CPU dependency checks; original checks remain |
| `config.v2.example.json` | Use `mh-quast`/`quast`; include Kraken2 classify/build/inspect launchers |
| **New** `tests/test_kraken_db.py` | Database publication, deduplication, source preservation, selection rules, failure and invalid-input coverage |
| `tests/test_metahopper_config.py` | Check complete launchers and backup-preserving tool updates |
| `tests/test_metahopper_diagnostics.py` | Check the additional diagnostic probes |

Kraken2 cleanup is still **off by default**. The new helper does not automatically
learn from every run, change any running job's database, or convert every Tiara
exclusion into a reference. It requires an explicit command and new output path.
The runtime version constants were not changed for this documentation/helper update.
