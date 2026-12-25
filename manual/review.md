# Reviewing bins


## 2. Review and save bins

Copy **only `<output-directory-name>.html`** to your computer or send it to a colleague.
Open it locally. All chart data, styles and scripts are embedded in that one file.
No AWS account, hosted app, companion folder, sequence file or file-access permission
is needed to explore bins or export assignments.

1. Compare candidate sets in **Bins** (genus taxonomy is selected initially),
   including QUAST and CheckM values. Taxonomy ranks other than genus have no
   quality scores by design; non-prokaryotic and catch-all genus groups are outside scope.
2. Open **BinaRena**, or click a bin name to select all its contigs. Change axes
   or bin-set colors, hover, zoom/pan, and lasso/click contigs. Quality axes refer
   to the current candidate color set. Edited bins do not borrow stale scores.
3. Enter a bin name and click **Save selection as bin**. The saved contigs leave
   the working plot, the selection/name are cleared, and the bin appears under
   **Saved bins** with its contig count and length. Enter an existing saved name
   to add more contigs to it. Opening a candidate bin does not choose a destination
   name automatically.
4. Click **Export saved bins (.tsv)**. This exports every explicitly saved bin,
   including ones hidden from the plot. Untouched candidate bins are omitted.
5. Transfer `metahopper_saved_bins.tsv` to the backend and supply it with the
   original V2 run directory to the [expansion helper](https://metahopper.readthedocs.io/en/latest/helpers/#expand-the-chosen-bins). The backend retrieves
   the sequences from its saved assembly and builds seed FASTAs automatically.

**Hide saved contigs** is on initially. Uncheck it to see saved dots, or click a
name under **Saved bins** to show/select that bin. **Unsave selection** returns its
selected contigs to the working pool and restores their starting candidate
assignments. **Undo** restores the previous assignments, saved/hidden state and
selection. Saving preserves the current axes, filters and zoom.

For workflows that retain the whole starting candidate set, expand **Complete
bin set** and use **Export complete bin set (.tsv)**. It includes untouched bins
and the edits made while saving. **Use this bin set** replaces that starting set
and clears saved bins after confirmation; it is not a prerequisite for saving.
The lasso preview closes with a straight line to its starting point. The report
exports assignments to the backend and has no assignment-file upload control.
Export the TSV to retain browser edits beyond the open report.

The TSV is readable text: two comment lines record the format version and run
identity, followed by `contig` and `bin` columns. Retain the metadata lines when
editing it manually. The backend rejects wrong-run files, duplicate contig owners,
unknown IDs, malformed rows and empty selections. The HTML does not contain genome
sequences. You can optionally load a matching local FASTA to download bins, as described below.
New V2 reports do not create
a companion folder or `metahopper_portable.zip`; files left from older V2 runs are
not needed for the new report. V1's portable ZIP behavior is unchanged.

Next: [expand the chosen bins](https://metahopper.readthedocs.io/en/latest/helpers/#expand-the-chosen-bins).

## Results and interpretation

| File or folder | Meaning |
| --- | --- |
| `v2_run.json` | Candidate phase state and requested backends |
| `candidate_bins.json` | Exact catalogue, bin memberships, FASTA hashes and candidate identity |
| `initial/` | Reused initial scientific stages, retained reads and the unexpanded catalogue |
| `binning/` | Shared prepared reference/BAMs; native and normalized binner versions |
| `quality/quality.tsv` | Exact-bin QUAST and CheckM metrics; reports/logs alongside |
| `<output-directory-name>.html` | Self-contained two-tab HTML; no companion folder or server needed |
| Expansion `selection/`, `versions/`, `versions.json` | Imported curated seeds, every produced mode and retention decisions |
| Expansion `chosen_bins.json`, `final/` | Chosen versions, inherited provenance, quality summaries and annotations |
| Expansion `metahopper_final_bins.zip` | Chosen FASTAs plus final downstream results |

The expanded report displays only chosen sequence versions. Original seeds and
alternative assemblies stay in `versions/` and their quality table, avoiding a
scatter plot containing both original and replacement contigs. Assignment exports from the expanded report refer to its expanded catalogue;
they do not match the original candidate catalogue required by the expansion helper.
Chosen FASTAs remain available in the backend `metahopper_final_bins.zip`.

QUAST runs without a reference and includes all submitted contigs (`--min-contig 0`).
It measures contiguity, not reference-confirmed assembly correctness. CheckM marker
models can be biased for reduced endosymbiont genomes and mixed/strain-level bins.
Compare biological evidence as well as scores. The automated tests exercise tool
contracts, standalone curation, browser-to-backend TSV handoff and integrity checks with synthetic sequences; real
COMEbin/TaxVAMB training and biological bin accuracy still need a server pilot.

## Familiar bin exploration controls

The V2 report uses the original report palette, table layout and BinaRena control
groups. Click a bin name to open BinaRena, select exactly that bin's contigs and
fit the view to them. Other contigs remain visible for context. The title and
selection count identify the chosen bin; **Restrict to bin** shows only its members.
**Details** opens that bin's QC and searchable contig table without changing tabs.

Click the magnifying-glass **Zoom** button to scroll at the cursor and drag to
pan. Selection mode supports a lasso; Shift adds to the selection. Fit plot,
Fit selection and Clear selection are separate controls. Switching between Bins
and BinaRena preserves the current zoom. Signed axis transforms and length, GC,
coverage and coding-density point sizes are available.

**Maximize** opens BinaRena full screen with zoom, pan, lasso, save, saved-bin
review and export controls. Axis/filter controls are available through **Plot
settings**, collapsed initially to give the chart more space. **Exit full screen**,
Escape or **Back to bins** returns to the normal layout without losing the view
or saved bins. If native fullscreen is unavailable, the viewer fills the browser
window instead. Tooltips and canvas hit testing follow the resized plot.

Name searches and exclusions use the displayed bin name, including **Unassigned**
for contigs without membership in the selected candidate set. For example, enter
`unass` under **Exclude names** to hide gray unassigned dots in a MetaBAT2 view.
This only filters the view; it does not change any bin memberships.

Point radius is proportional to the selected value divided by the largest value
passing the filters, raised to the selected power. There is no minimum dot radius:
**Coverage → Cube** makes low-coverage dots very small or invisible. The count below
the plot reports dots too small to draw. They are also excluded from hover/lasso
hit testing. Already-selected dots remain visible. **Uniform size** restores all
dots passing the filters, including ones with zero or missing sizing values.

Scale choices run from **Compress large values** (logarithmic, cube root, square root),
through **Linear**, to **Expand large values** (square, cube). Point-size scales
use the same grouping, with **Uniform size** selected initially. Coverage axes start
with **Logarithmic (includes zero)**, using `log10(1 + depth)` to retain zero-depth
contigs while spreading out lower values. Other axes start linear. You can change either scale.
Root/log scales help separate low-coverage contigs when a few contigs have very
high coverage; square/cube emphasize high values. Log10 requires positive values,
so zero-valued contigs are omitted on that axis. Signed powers keep negative PCA
coordinates available.

Scaling changes spacing, while axis tick labels and hover values remain in original
units. **Coverage (×)** always means mean read depth; it is never displayed as depth
squared or cubed. Nonnegative measurements fit above zero; signed ordination axes
can still extend below zero. Axis titles identify nonlinear spacing.

**Search names** and **Exclude names** match contig IDs and the current bin/colour
labels, case-insensitively. Comma-separated terms match any term. For example,
exclude `unclassified` to hide matching dots. Name filters do not change curated
assignments or the exported complete bin set. Hidden points are removed from the
active selection so a subsequent assignment only changes visible selections.

Refresh the HTML for a completed candidate run without running analysis tools:

```bash
python "$HOME/bin/MetaHopper/MetaHopper.py" \
  --refresh-report /data/project/Sample01
```

The saved candidate identity and quality-file hashes are checked; existing TSV
exports remain compatible with backend expansion. Finish and export an existing
curation before switching to the refreshed HTML. Browser edits belong to the open
page and are not carried into a newly generated report.

For new runs, [Kraken2 eukaryotic-read depletion](https://metahopper.readthedocs.io/en/latest/host-filtering/) is available before
MEGAHIT. It is off by default and requires a separate, appropriate database.


## Load an assembly graph locally

Select contigs in BinaRena, click **Assembly graph**, then **Load assembly graph**.
Choose the matching preliminary assembly's GFA1 file (`.gfa` or `.gfa.gz`); for a fresh
V2 MEGAHIT run this is `initial/megahit/assembly.gfa`. A run created with
`--from-run` keeps the graph at `megahit/assembly.gfa` in the original source run.
A supplied graph is under `initial/assembly/preliminary_graph.gfa` (or `.gfa.gz`).
The browser reads the file locally. It is not uploaded or embedded in the shared
HTML. Load it again when reopening the report.

The viewer matches exact segment or path names and checks available lengths.
For same-name segments containing sequence, it also verifies the report's sequence
fingerprint on either strand. Wrong-sequence matches are rejected. Path names and
sequence-free segments cannot be sequence-verified; use the graph from the same
assembly. See **Mapping details** for matched and unmapped contigs. Renumbered
segments cannot be matched by numeric suffix or equal length alone.

Orange nodes belong to the selected contigs; gray nodes connect them. The viewer
finds connecting paths, including intervening unselected segments, or shows
separate components when no path connects them. Segment widths reflect length;
hover shows length and available coverage. Choose a component under **Display** to inspect one group. Scroll to zoom, drag
to pan, **Fit graph** to reset, or **Download SVG** to export. These controls also work while
BinaRena is maximized. Graph inspection does not change bin assignments.

These colors do not represent coverage. Hover depth comes from a GFA `dp`/`DP`
tag or a same-name, same-length report contig with a compatible sequence fingerprint.
The lookup includes report contigs outside your selection. Intermediate MEGAHIT
segments often have neither source of depth: **unavailable** means unmeasured,
not zero. A whole-contig/path depth is not assigned to its smaller segments.

Only explicit GFA `L` links establish connectivity. This is an undirected
connectivity view, not a claim that an orientation-consistent genome traversal
exists. Jump/gap and containment records do not create links. The node limit
starts at 500 and can be increased to 2,000; the viewer refuses an oversized
selection or path display instead of silently omitting selected segments. A
search that reaches 250,000 segments reports unresolved connectivity rather than
claiming disconnection. Parsing runs in a background browser worker, with limits
of four million segments and ten million links.

### Select and export a graph path

**Possible routes** previews alternatives through the selected graph, including
small gray connectors. Select a route to highlight its links and show the order
and direction through each segment. **Start** and **End** narrow the list to a
particular pair of selected segments. Previews do not repeat segments; loops
are therefore not expanded indefinitely. Search/display limits and incompatible
endpoints are reported explicitly. These alternatives describe graph topology,
not independent evidence that a route is a complete chromosome.

Click a starting segment, then click linked segments in order. A blue outline and
the ordered segment names show the chosen path. **Undo last segment**, **Clear path**
and **Reverse path** let you correct it. A pan gesture does not select a segment.

Include gray connecting segments between the orange selected contigs. Green
outlines and **Next linked segments** buttons show unambiguous continuations from
the current oriented path end. Use those buttons for very short connectors;
their length bars stay proportional while their invisible click targets are
larger. Disconnected components cannot be joined, and a visible connection can
require reversing the path before extending its other end.

**Export path (.tsv)** saves segment IDs, order, strands, overlaps, lengths and
available sequence fingerprints. **Export path (.fasta)** reads sequences from
the loaded GFA and joins the explicitly chosen route, respecting reverse strands
and removing exact matching overlaps. Unknown overlaps, complex alignment CIGARs,
missing sequences or disagreements block joining. The path TSV remains available
for review. No path through a branch is chosen automatically, and a joined path
is not proof of a correct genome assembly.

If the GFA uses `S ... *`, load a matching segment FASTA under **Local assembly**
when available. A final contig FASTA cannot supply sequences for intermediate
segments it does not contain. To resolve a TSV on the backend:

```bash
python "$HOME/bin/MetaHopper/helper_scripts/metahopper_export.py" \
  --path /data/curation/metahopper_graph_path.tsv \
  -i /data/project/Sample01 \
  -o /data/curation/selected_path.fasta
```

The helper automatically finds the saved assembly, source graph and matching segment sequences.
The helper checks the specified oriented GFA links, fingerprints and overlaps;
it refuses partial exports and existing output filenames.

## Download saved bins as FASTAs

The report still works as a single HTML without sequence files. If you also have
the matching assembly locally, click **Load assembly FASTA** under **Local assembly**
and choose `.fasta`, `.fa`, `.fna` or its gzip version. The file is read locally,
with IDs, lengths and sequence fingerprints checked against the report.

Click **Download saved bins (.zip)** to get one FASTA per saved bin, plus
`assignments.tsv` and `selection.json`. **Complete bin set** also offers a ZIP
including untouched baseline bins. ZIPs can be given directly to `metahopper_expand.py`
with the original run directory. Browser ZIPs use uncompressed entries to work
offline without extra libraries; the backend helper writes a directory of FASTAs.

Use `assembly.fasta` for both fresh and imported
candidate runs. This is the exact catalogue named in `candidate_bins.json`.
Equivalent FASTA wrapping/order and extra contigs are accepted; any matching ID
with changed sequence is rejected. If a requested bin member is missing, no partial
ZIP is downloaded. Loading files does not embed them in the HTML or save browser edits.

When sequences are only on the server, export the saved-bin TSV and run:

```bash
python "$HOME/bin/MetaHopper/helper_scripts/metahopper_export.py" \
  --bins /data/curation/metahopper_saved_bins.tsv \
  -i /data/project/Sample01 \
  -o /data/curation/saved_bins
```

This only extracts FASTAs. It does not recruit reads, reassemble, or run annotation.
Older TSVs without per-contig fingerprints require the exact catalogue FASTA.


