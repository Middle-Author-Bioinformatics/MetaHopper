# Resume and reuse

## Continue a run

```bash
python MetaHopper.py --resume /data/Sample01
python MetaHopper.py --resume -o /data/Sample01 -t 24 --memory 128
```

Both forms restore saved input paths and analysis settings. Repeated `-1`/`-2` flags are ignored. Explicit resource options override saved values. Resume continues the same directory; use a new `-o` for a new analysis.

Completed stages are reused only when their input/settings/output records match. A failed stage retries. If scientific analysis is complete, candidate binning and quality assessment can resume from saved canonical results and retained reads, even if the original raw inputs have moved.

An early failed run can be retried using its original command without deleting its output directory. Once analysis has completed, use `--resume`.

## Refresh only the report

```bash
python MetaHopper.py --refresh-report /data/Sample01
```

This verifies the completed candidate catalogue and saved quality results, then changes only the HTML. It does not rerun assembly, taxonomy or quality assessment. Exported assignments remain tied to their matching catalogue.

## Saved state and logs

| File | Contents |
| --- | --- |
| `run.json` | Saved settings, workflow and completion state |
| `pipeline.log` | Stage timeline |
| `pipeline_status.json` | Overall and per-stage status |
| `work/checkpoints/` | Verified completion records |
| `logs/` | Tool diagnostics |

phyloFlash failure is recorded separately and does not block the rest of the workflow. A failed survey has no successful checkpoint; rerunning the scientific stages can retry it.

## Earlier runs

The single command can continue earlier curation runs with `v2_run.json` and `initial/`. They retain their saved layout. The old entry points are under `deprecated/`. The public unsupervised workflow has been retired; use the curation command and the separate expansion helper for new work.
