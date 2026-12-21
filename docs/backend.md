# Server use and local reports

Run `MetaHopper.py` on the server containing the reads, configured environments and databases. Download only the named HTML for interactive review. Its graph topology and metrics are embedded; it does not contain all contig sequences.

## Refresh a local report

```bash
python /path/to/MetaHopper/MetaHopper.py --refresh-report /data/Sample01
```

This updates `/data/Sample01/Sample01.html` from verified saved outputs. It does not rerun biology or change assignments exported previously. Keep the matching run on the server for FASTA export and expansion.

Use [the four workshop helpers](helpers.md) for export, expansion, pathways and comparison. Expansion has its own output directory and report. Earlier curation runs remain readable with their saved `initial/` layout.
