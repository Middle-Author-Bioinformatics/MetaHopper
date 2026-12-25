## Resolve moved candidate runs from their current directory

- Resolve catalogue, taxonomy and candidate-bin paths inside the supplied run folder, including legacy `initial/final/` and current layouts. Preserve the original registry, candidate signature and exported curation identity; verify the same file hashes.
- Use the current copy even when an older copy still exists. Reject changed files and paths escaping the selected run. Cover moved/renamed native-run expansion, retained QC reads, FASTA export and report refresh.
- Clarify that `--bins` must name the actual exported directory, which can be beside the run folder.

## Competitive expansion and phyloFlash-only surveys

- Map retained reads once against the full candidate catalogue, keeping unselected contigs as competitors. Require MAPQ >= 10, assign each template to at most one curated bin, and exclude ambiguous/cross-bin/unselected-mate assignments. Retain unmapped partners of confident selected reads and assemble each bin separately.
- Reuse verified competitive read pools after an assembly failure; distinguish the new policy from older independent-recruitment outputs. Keep per-bin depth caps and before/after CheckM/QUAST results.
- Add `MetaHopper.py --phyloflash-only` with paired or single reads. Run only the existing rich SSU survey, require only its configuration/dependencies, retain public native results under `phyloflash/`, and continue automatically from the same output folder. Survey-only failures return an error; full-workflow survey failures remain nonfatal.

## Graph route previews and distinct bin colors

- Preview alternatives between selected graph segments, including connecting segments, and select a route to highlight its links, numbered order and direction. Start/end controls focus the search; repeated segments, conflicting overlaps and preview limits are handled explicitly.
- Assign bin colors together for visual separation instead of hashing each name to a hue. Keep assignments stable during filtering and label additions; provide editable legend swatches and a reset for the current coloring mode.

## Selecting short graph connectors

- Give graph segments larger invisible click targets while retaining bars proportional to segment length. Display buttons and green outlines for valid next segments, including tiny gray connectors.
- Keep the current oriented path visible when a selection is rejected and identify its end in the message. Preserve GFA orientation, ambiguity and disconnection checks; connecting segments remain explicit path steps.

## Expansion failure diagnostics

- Retain failed Unicycler working files, including its SPAdes logs, and report their directory. Remove native temporary files only after successful assembly processing.
- Capture verbose Unicycler/SPAdes output in the expansion log. Failed attempts remain available when the same command retries them; completed compatible bins are reused.

## Simplified genome annotation command

- Keep only `-i`, `-o`, `-c`, `-t` and `-j` as analysis options in `metahopper_annotate.py`. Supply a bacterial genome FASTA folder, an output folder and the existing Bakta configuration.
- Always use bundled PathwayGenie, HMMs and rules with the active Python environment, including when a shared JSON contains older PathwayGenie overrides.
- Continue interrupted annotation automatically. Keep installation diagnostics working without the removed `check` action and update documentation examples.

## Annotation helper name and dependency errors

- Rename the public helper to `helper_scripts/metahopper_annotate.py`. Its normal run performs Bakta annotation followed by PathwayGenie; the former name is retained under `deprecated/`.
- Describe the analyses directly in command help and startup output. Keep verified-result reuse for interrupted runs.
- Identify the selected Python interpreter and how to install Biopython when the PathwayGenie dependency check fails, before starting Bakta.
- Update helper commands and explain recovery of older expansion runs that stopped during annotation.

## Bakta pathway reports and workshop helper cleanup

- Keep export, expansion, pathways and summary commands in helper_scripts; move implementation modules to bin and retired QC/Bakta commands to deprecated.
- Analyze folders of bin FASTAs with Bakta and the bundled pathway HMM panel. Use GenBank CDS coordinates, preserve pseudogene and partial flags, and exclude those loss-only calls from intact completion scores.
- Add offline sample/cohort heatmaps with gene and pathway views, evidence details, filtered TSV/SVG exports and a master XLSX workbook. Keep failed bins unassessed and reject incompatible panels or changed evidence.
- Recruit the optional pooled SPAdes read set using standard BWA sensitivity while retaining stringent coverage mapping and the existing competitive manual Unicycler expansion.
- CheckM/QUAST remain automatic after main-workflow bin creation and manual expansion. Export and manual expansion interfaces are unchanged.

## V2 local sequence exports and stable plotting (2.0.0-dev11)

- Start coverage axes logarithmically, retaining zero-depth points, and use
  uniform dot sizes by default. Keep the plot margin stable through zoom,
  normalize wheel units and redraw at most once per animation frame.
- Resolve graph coverage against all matching report contigs, including ones
  outside the selection. Keep unavailable depths explicit and distinguish
  selected/context colors from coverage.
- Add ordered, oriented graph-path selection, undo/reverse/clear and TSV/FASTA
  export. Join only exact verified overlaps; ambiguous links or missing sequence
  cannot silently produce an assembled path.
- Add local FASTA/gzip loading and saved/complete bin FASTA ZIP exports, with
  sequence verification and existing expansion-helper manifest compatibility.
  Standalone HTML/TSV review remains available without local sequences.
- Add metahopper_export.py for backend bin-TSV/FASTA and path-TSV/GFA exports,
  preserving source files and refusing existing output files. Add tests and docs.

## Curation documentation and eukaryotic reference updates

- Present assemble/curate/expand as a main documented route while retaining the
  unchanged MetaHopper.py one-pass workflow and its reference instructions.
- Consolidate CPU binning, QUAST and Kraken2 software setup. Extend the config
  helper with all launchers and explicit backup-preserving --add-tools; add
  --v2 installation diagnostics for interfaces and CPU dependencies.
- Add metahopper_kraken_db.py: extract agreeing Tiara/DIAMOND eukaryotic calls
  or accept reviewed FASTAs, deduplicate tracked additions, and rebuild/verify a
  new mixed Kraken2 database version without modifying the source database.
- Document correct graph locations, portable HTML/TSV review and optional
  cleanup. Preserve runtime identifiers; see docs/documentation-update.md for
  a file-by-file review of additions, removals and moved material.

## V2 unassigned filters, point sizes and local graphs (2.0.0-dev10)

- Match missing bin membership as the displayed name Unassigned, so searches
  and exclusions work in MetaBAT2 and other candidate sets.
- Remove the dot-radius floor. Square/cube sizing can hide low-value dots;
  report tiny-dot counts and exclude them from hover/lasso hit testing while
  keeping selected dots inspectable. Uniform size restores filtered dots.
- Add offline GFA1/gzip loading for selected contigs. Match exact segment/path
  names, check lengths and available segment sequence fingerprints, and display
  actual connecting segments or disconnected components. Never infer links from
  taxonomy or numeric suffixes. Keep incomplete search results explicit.
- Parse large graphs in a worker; bound displayed nodes and path searches. Add
  graph hover coverage, pan/scroll zoom, fit and SVG export in normal/fullscreen
  layouts. Preserve the standalone HTML and existing TSV expansion handoff.

## V2 saved-bin workflow and fullscreen (2.0.0-dev9)

- Make bin destinations explicit: opening a candidate no longer pre-fills its
  name, and saving clears the selection/name and confirms success beside the
  controls. List explicitly saved bins with counts/lengths and a saved-only TSV
  export. Retain complete-set export under a separate disclosure.
- Hide saved contigs from the working plot by default, across colour sets;
  preserve axes, filters and zoom. Support saved-bin review, adding members,
  unsaving and Undo without removing sequences from the catalogue.
- Add Maximize with zoom/lasso/save/export available, collapsible plot settings,
  native fullscreen plus a browser-window fallback, responsive canvas sizing
  and Escape/Back exits. Keep tooltips inside the fullscreen panel.

## V2 axis units and scale choices (2.0.0-dev8)

- Fix nonlinear axis ticks: transform dot positions while showing tick values
  in original units. Coverage stays in × at every scale; axis titles identify
  nonlinear spacing. Keep saved coverage and hover values unchanged.
- Fit nonnegative measurements above zero, preserve signed ordination axes,
  format extreme ticks compactly and reserve label space. Use the same plot
  geometry for dots, zoom and pan.
- Group scale controls from compression through linear to expansion, with
  formulas and a short explanation. Apply the same grouping to point sizes.

## V2 direct assignment and lasso preview (2.0.0-dev7)

- Enable assigning/removing selected contigs without a separate start-curation
  step. On the first edit or export, copy the complete displayed candidate set;
  preserve untouched bins and make the first edit undoable. Keep explicit set
  replacement available as **Use this bin set**.
- Remove the browser assignment-file upload and its parser. Keep full TSV export
  and backend expansion-file validation unchanged.
- Close the lasso preview back to its starting point while drawing, matching
  the polygon used for selection.

## V2 viewer restoration and optional Kraken2 depletion (2.0.0-dev6 / 1.227)

- Restore the original report palette and BinaRena control layout. Bin-name links
  select/focus the clicked bin; add separate bin details, restrict-to-bin, visible
  name inclusion/exclusion, scroll zoom/pan, signed axis scaling and stable zoom
  on tab switches. Keep full-set TSV curation/export and hidden-point integrity.
- Add `MetaHopperV2.py --refresh-report RUN` to update completed candidate reports
  from checked saved results without invoking analysis tools or changing TSV identity.
- Add opt-in `--kraken2-db` / `--kraken2-confidence` before MEGAHIT, after QC and
  optional host mapping. Keep non-eukaryotic/unclassified fragments and disjoint
  passing paired/single streams; record counts, database identities and timing.
  Propagate retained reads through mapping, binning and expansion. Defaults and
  the V1 output/report structure remain unchanged.

## V2 COMEbin marker-seed limits (2.0.0-dev5)

- Recognize the specific COMEbin status-3 insufficient-marker-seed outcome only
  after verifying saved inputs/settings and independently checking marker hits.
  Record an explicit skipped method and continue to TaxVAMB, quality assessment
  and the standalone dashboard. Keep other backend errors fatal.
- Resume an existing matching failure without repeating training, mapping or
  completed MetaBAT2 work. Preserve the failed attempt, embeddings and logs;
  save checked evidence hashes in a separate skip receipt. Keep V1 unchanged.

## V2 older paired-QC compatibility (2.0.0-dev4)

- Import completed older paired-only runs that have fastp JSON and retained R1/R2
  FASTQs but no read manifest. Validate pair synchronization and actual read/base
  totals in one read-only scan, retain metadata hashes for resume/expansion, and
  leave all source files unchanged. Existing raw-read paths can be obsolete.
- Reject missing, inconsistent or ambiguous merged/orphan evidence; keep modern
  QC and host-filter manifest requirements and the main pipeline unchanged.

## V2 completed-run import (2.0.0-dev3)

- Add `--from-run` to import completed V1 preliminary assembly, taxonomy, retained
  membership, coverage and ordination into a separate V2 directory. Reconstruct
  six rank partitions without repeating QC/MEGAHIT/DIAMOND or touching old results.
- Keep accepted old reassemblies out of the pre-expansion catalogue; preserve
  source provenance/hashes and use the original retained reads/full reference for
  new binning mappings and post-curation expansion. Reject changed/missing source
  inputs and active source writers; retain V2 resume/cache behavior.

## V2 standalone curation report (2.0.0-dev2)

- Share one HTML file with all bin/scatter data, styles and scripts embedded.
  Remove the V2 companion FASTA picker and browser FASTA/ZIP exporter.
- Export/reload a small contig-to-bin TSV bound to the source run. Accept that
  TSV or saved curation JSON in the expansion helper, retrieve verified sequences
  from the backend catalogue, and build seed FASTAs before recruitment/analysis.
- Keep earlier V2 FASTA ZIP/directory inputs compatible and V1 unchanged.
  Final FASTA/results ZIP generation remains a backend step.

## V2 experimental entry point (2.0.0-dev1)

- Add `MetaHopperV2.py` alongside the unchanged V1 pipeline. Reuse initial stages,
  generate all taxonomic partitions, three MetaBAT2 presets, COMEbin and TaxVAMB,
  and evaluate genus/prokaryotic taxonomic bins and every additional bin with
  QUAST and CheckM before manual curation.
- Add a two-tab portable Bins/BinaRena report with full-set curation, lasso,
  zoom/pan, point scaling, undo, saved JSON and verified curated FASTA ZIP export.
- Add `helper_scripts/metahopper_expand.py`: validate exported seeds, competitively
  recruit reads, compare Unicycler modes and marker/retention guards, retain
  candidate provenance, then annotate chosen FASTAs with Bakta and PathwayGenie.
- Document additional backend/QUAST setup and separate V2 output directories.
  External-tool orchestration is tested with synthetic tools; biological accuracy
  and real neural-backend training remain server-pilot work.
- Fix phyloFlash diagnostics option order: DBHOME must be parsed before -check_env.

# Unreleased

- Consolidate standalone commands in helper_scripts/, required runtime modules/assets in bin/_internal/, and regression fixtures/tests in tests/. Update pipeline/wrapper calls, imports, CI and docs. Remove retired pipeline snapshots, the unused AI example configuration and the one-off report styling patch; preserve main MetaHopper.py invocation and saved outputs.

- Complete binning installation instructions with CPU PyTorch, compatible CheckM/setuptools pins, reuse of the existing CheckM database inside COMEbin, configuration updates, dependency checks and explicit method selection.

- Keep MetaHopper.py as the pipeline entry point; remove the dispatcher and AI scripts/options. Move standalone tools into helper_scripts/.
- Add deterministic multi-run summaries and standalone manifest batches, alongside comparative gene-content matrices. Simplify the Read the Docs guides.
- Integrate optional MetaBAT2, COMEbin and TaxVAMB candidate bin versions into the main pipeline with verified reuse and portable FASTA/TSV outputs.
- Simplify BinaRena colour choices and add marker sizing by length, GC, coverage or coding density with selectable transforms.

- Validate every recovered named genus across discovered samples before gene-content export; stop on missing/stale/failed analyses and save a TSV/JSON audit. Include interrupted samples, detect deleted bin FASTAs and inconsistent HMM evidence, and distinguish verified non-bacterial scope skips. Embed the audit; permit partial exports only with an explicit incomplete-report override.
- Compare a common fully assayed HMM component set; move unsupported/fusion-only components into a separate assay-limitations list. Label completed negative searches “No qualifying HMM hit”, distinguish unrecovered bins and show only present statuses in legends.

- Offer separate Bakta annotation and input-verified PathwayGenie HMM views within each genus comparison. Preserve candidates, unassayed components and unavailable results; add offline filtered PNG export alongside SVG/TSV.

- Remove the portable ZIP size ceiling and its CLI option. Report generation packages all included results automatically, without a size setting; retain atomic archive replacement and file-integrity checks.
- Automatically select genus comparisons when any sample has saved completeness >20%, retain all sample rows per selected genus, and save selection evidence. Higher-rank fallback and unclassified bins do not qualify.
- Replace ambiguous matrix question marks and the category-only legend with distinct gene-state colours, explicit not-detected/unassessed states, custom hover/pinned evidence, within-genus navigation, quality metadata and filtered SVG/TSV exports in a self-contained responsive dashboard.

# MetaHopper 1.226 (pre-shipment)

- Add opt-in host-reference subtraction after QC and before MEGAHIT, propagating retained paired/single reads into coverage, recruitment, reassembly and inspection. Default removes a pair if either mate maps; an explicit flag rescues unmapped partners.
- Add a shared, locked, content-keyed Bowtie2 index cache, retained-read accounting, checkpoint reuse and saved host-filter evidence in report provenance and portable packages. Batch mode forwards host options.
- Clarify CheckM defaults across main, batch and genus-only postprocessing entry points, and single-library versus folder input. CheckM defaults remain unchanged.

# MetaHopper 1.225 (pre-shipment)

- Retain disjoint paired, merged and passing-orphan streams through QC, assembly, mapping, inspection and guarded reassembly. Added a QC manifest, configurable 50 bp length default, and versioned retention checkpoints.
- Create a results-only portable ZIP with HTML, every bin FASTA, matching assembly, graph sources, annotation and provenance. Enforce the measured 1000 MB compressed default cap without silently dropping files; add a browser companion-folder loader.
- Add protein/nucleotide copy and NCBI BLAST search-form transfer to gene/pathway dialogs, explicit BinaRena zoom/clear-selection buttons, and graph component exploration for large selections. Hosted BLAST needs the companion viewer update.
- Add opt-in, experimental bounded end-k-mer recruitment for explicit small named bins, with finite rounds, original-pool/absolute growth budgets, competitor screening and existing assembly acceptance gates.

# MetaHopper 1.224 (pre-shipment)

- Added an optional AI run-summary module and pipeline flag. Deterministic tables preserve saved bin metrics, CheckM estimates, per-bin pathway state and component unions across a single rank.
- Added configurable OpenAI Responses, OpenAI-compatible chat and Anthropic HTTP adapters with environment-held credentials, bounded single requests, no automatic retries, evidence-ID validation and content-based reuse. Offline preparation requires no API.
- Added evidence/provenance files and separate HTML/Markdown reports. Report regeneration/publication never calls a model. Existing analysis defaults and QC behavior remain unchanged.

# MetaHopper 1.223 (pre-shipment)

- Standardized the current runtime and CLI version at 1.223; earlier internal 2.x labels remain historical. Added `--version`. Existing run manifests are not rewritten.
- Replaced the long README with current installation, usage and backend entry points and a structured MkDocs manual covering results, graph exports, annotation, pathways, gene-content matrices, reuse and troubleshooting.
- Added the base Conda environment specification, Read the Docs configuration and strict documentation-build CI. Hosted documentation still requires project import.
- Documented the existing merged graph interaction improvements, Vidania table-11 default and comparative gene-content exporter, including how to refresh client reports without rerunning scientific stages.

## Historical internal version labels

The entries below retain their original labels and describe their own snapshots.

# MetaHopper Lean 2.2.3

- Report regeneration retries missing MEGAHIT graph exports and reports export errors. Retained contig IDs take precedence; conflicting intermediate identifiers are namespaced instead of failing the complete export.
- Restored reliable point hover with CSS-coordinate scaling, fixed canvas height, viewport-aware tooltips, pointer capture and drag cancellation after pointer loss or blur.
- Added per-bin FASTA downloads, sample-cloud graph catalogue loading, automatic cloud FASTA use for manual sub-bin exports, and source-GFA downloads when published assets are available.
- Bakta metadata and known schema compatibility are checked before heavy pipeline stages. A separate repair helper can add only a verified missing database type, with backup and native validation.
- The companion AWS viewer/publisher update stores immutable sample assets, embeds exact S3 object keys/checksums, and uses a scoped authenticated parent/iframe bridge while preserving report network isolation.

# MetaHopper Lean 2.2.1

- Added a taxonomic-name search above the Bins table. Nonempty searches find matching bin names across ranks and retain each row's rank, size, CheckM scores when available, and refinement information. Matching ignores case and normalizes spaces/underscores. Clear or Escape restores the previously selected rank.

# MetaHopper Lean 2.2.0

- Report navigation now contains only Bins, BinaRena and Annotation. The three requested summary cards appear above Bins, which opens at Phylum with no combined all-ranks option.
- Existing output directories automatically reuse verified successful stages. Added parent-directory pipeline.log and pipeline_status.json, input/settings/output checks, compatibility with older completion proofs, and --force-overwrite to bypass enabled-stage caches.
- Cached final-bin work, taxonomy voting, ordination, CheckM and inspection. Failed reassemblies retain their read pools and retry; already completed candidates do not remap just because their pools were deliberately cleaned up.
- --resume now merges explicit CLI options with stored arguments and current defaults. Force overwrite is never inherited by the next invocation.

# MetaHopper Lean 2.1.0

- Expansion outcomes now appear as compact Bins-table summaries with actual before/final contig and size changes. The separate Expansion tab is removed. CheckM scores remain visible when present, including fallback to rank-qualified raw CheckM records. Missing contamination no longer passes the Overview quality badge.

- One shared, opaque colour mapping for scatter points, graph nodes and the legend. The legend can show every category. Manual assignments use an explicit Manual sub-bin colour mode.
- Lasso-selected contigs can open a GFA1 graph neighbourhood, with source isolation, orientation-aware links, pan/zoom, node details and SVG export.
- Report generation discovers source graphs and resolves final contigs through provenance, preserved assembler aliases or unique exact sequence matches. Unavailable or ambiguous mappings remain explicit.
- New runs preserve Unicycler contig-to-graph identifiers. --assembly-graph retains an optional preliminary GFA.
- Optional per-bin Bakta annotation at one rank, with a standalone existing-run command, genetic-code metadata, content/configuration caching, per-bin failure handling and raw output preservation.
- Annotation summary tab and normalized features.tsv / modules.json outputs for later specialist modules. Dedicated pathway, BGC and virulence-screening modules remain not_run.
- Preliminary reports now select the preliminary FASTA for manual extraction, even when final/ is present.

# MetaHopper Lean 2.0.0

## What 2.0.0 restores from 7.4
- **Classification.** It uses 7.4's bitscore-weighted vote for each rank: hits within 0.9 of the best bitscore, at most 5 hits per ORF, minimum support 0.5, and an `all` or `named` denominator. On 400 random test contigs it gave the same result as `classify_contig` in 7.4. Hit lineages now come from DIAMOND `staxids` plus the NCBI taxdump, so class and order are available.
- **DIAMOND settings.** These match 7.4: `--evalue 1e-5 --max-target-seqs 25`, default sensitivity. You can override them with `diamond_args` in the config.
- **Kingdom exclusion.** Contigs voted Metazoa or Viridiplantae at kingdom level are excluded, as in 7.4. They go to `classification/excluded_animal_plant_contamination.fasta`.
- **Output layout.** The layout is 7.4's: `classification/`, `bins/<rank>/` (plain 70-column FASTA, `bin_membership.tsv`, `summary.tsv`, `reassembly_summary.tsv`), `binarena/`, `reassembly/`, `final/assembly/`, `final/classification/`, `final/bins/`, `final/binarena/` and `inspection/`.
- **Report and inspection.** `metahopper_report.py` and `metahopper_inspect.py` are byte-identical to the 7.4 copies. Inspection runs by default with `--inspect endosymbionts`, as in 7.4.
- **BinaRena.** The BinaRena table has the same columns as 7.4. It includes 4-, 5- and 6-mer PCA (with t-SNE and UMAP as options), GC, coverage, covered fraction and coding density. K-mer counting now uses numpy and gives the same results as 7.4's `count_kmers`.

## New in 2.0.0
- **Fallback names.** A contig with no call at the bin rank is named after its nearest called higher rank: "Enterobacteriaceae bacterium", "Sodalis sp.", "unclassified Bacteria". Only contigs with no call at any rank go to `Unclassified`.
- **Small bins merge upward.** A bin under `--min-bin-length` (50 kb) is renamed after the next called higher rank, so a small Escherichia bin joins "Enterobacteriaceae bacterium". This repeats until every bin is big enough. Anything still too small ends in one "unclassified \<domain\>" bin per domain.
- **Ranks.** The default ranks are `phylum,class,order,family,genus,species`; set them with `--ranks`.
- **No composition splitting.** Bins are not split or recruited by coverage, GC or k-mers. Composition is exported to BinaRena for manual splitting.
- **Plain FASTA bins.** `Unclassified.fasta` is one shared file, linked from every rank folder.
- **One mapping pass.** A single stringent BWA pass gives per-contig depth, covered fraction and read pools, with every contig present as a competitor.
- **Reassembly.**
  - It runs at one rank (`--reassemble-rank genus`) and skips domain-only catch-all bins.
  - The 1.0.2 limits are kept: 20 Mbp bin cap, downsampling to 200×, 4 h timeout, Bacteria/Archaea only.
  - Unicycler output must pass the 7.4 retention check: at least 95% of the original sequence aligned at 95% identity, length between 95% and 125% of the original, and fewer contigs or a higher N50. Otherwise the original contigs are kept.
- **Final taxonomy.** It is inherited from the preliminary calls (7.4 bin consensus), with no second DIAMOND run. Reads are remapped only when a bin was accepted.
- **ORF cap.** At most `--max-orfs-per-contig` ORFs per contig (default 10, or `all`) go to DIAMOND. They're evenly spaced along the contig by default; `--orf-selection first` takes the first N instead.
- **Tiara prefilter.**
  - Eukarya contigs are removed from the search by default.
  - Unknown and organelle contigs above 40% coding density are still searched (`--rescue-coding-density`).
  - `--rescue-eukarya` applies the same threshold to eukarya.
  - A 2% audit sample of removed contigs is searched anyway. If DIAMOND calls an audited contig Bacteria or Archaea, it is binned.
- **Length filter.** `--min-contig-len 1000` applies to preliminary and reassembled contigs.
- **Resume.** `--resume RUN_DIR` reuses QC, assembly, Prodigal, Tiara, DIAMOND, mapping and each finished Unicycler bin.

## Tools
fastp, MEGAHIT, Prodigal, DIAMOND (database with taxonomy), bwa, Tiara and phyloFlash.
- Reassembly: Unicycler and minimap2.
- Inspection: bowtie2 and samtools.
- `--checkm`: CheckM.

## Report refresh for existing runs

- Add `metahopper_report.py --view curation` to display saved unsupervised bins
  in the current supervised Bins/BinaRena viewer without rerunning analysis.
  Preserve original results and validate bin sequences against the selected
  assembly. Label saved CheckM results and preserve TSV/FASTA export identity.
- Detect supervised runs before legacy layout discovery so a report refresh
  cannot replace the current viewer with the older analysis report. Support
  custom output paths and atomic HTML replacement. Explain the two report
  views and separate copied report paths in the documentation.

