# Continue and reuse saved runs

Repeat the original command, or supply only the existing output folder:

```bash
python MetaHopper.py -o /data/Sample01
python MetaHopper.py -o /data/Sample01 -t 24 --memory 128
```

Saved inputs, settings and verified completion records determine which stages
need work. Unfinished, missing or invalid stages retry automatically. Explicit
resource options override saved values. Repeated read flags reuse saved inputs.
A new output folder starts a new analysis and requires inputs and configuration.
There is no `--resume` flag.

When the scientific analysis is complete, candidate binning and quality assessment
can continue from saved contigs and retained reads even if raw inputs have moved.
Keep `intermediate_files/` for continuation and expansion. Files alone are not
proof that a stage finished.

## Refresh the report

```bash
python MetaHopper.py --refresh-report /data/Sample01
```

This verifies the catalogue and saved quality results, then updates the HTML.
Exported assignments remain tied to their matching catalogue.

## Move a completed run

For export, expansion and report refresh, supply the run's current directory.
Native runs can be moved, copied or renamed with their complete directory tree,
including older `initial/final/` layouts. Internal catalogue, taxonomy and bin
paths are resolved within this copy; metadata and recorded identities are kept
unchanged, and original file hashes are still checked. An imported run also
requires its explicitly linked external source and retained reads to remain
available.

## Saved state

| Path | Contents |
| --- | --- |
| `run.json` | Saved settings and completion state |
| `intermediate_files/pipeline.log` | Stage timeline |
| `intermediate_files/pipeline_status.json` | Per-stage status |
| `intermediate_files/work/checkpoints/` | Verified completion records |
| `intermediate_files/logs/` | Tool diagnostics |

Earlier runs keep their original layout and continue with the same `-o RUN`
command. Their files are not moved automatically. All helpers recognize the
current and older layouts.
