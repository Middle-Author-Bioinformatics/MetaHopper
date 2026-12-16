# Resume and reuse

## Curation workflow

```bash
python "$HOME/bin/MetaHopper/MetaHopper-supervised.py" --resume /data/project/Sample01
python "$HOME/bin/MetaHopper/MetaHopper-supervised.py" --refresh-report /data/project/Sample01
```

`--resume` continues compatible completed work; `--refresh-report` changes only
the HTML from a completed candidate run. Reusing an older one-shot run uses
`--from-run` and a separate new output directory. Repeating `-o` on a nonempty
V2 directory is rejected; use `--resume`. Keep retained reads and imported source
runs available for later expansion.

## One-shot workflow

The commands and checkpoint details below apply to **MetaHopper-unsupervised.py**.

Repeating a command with an existing `-o RUN` automatically checks completion
records and reuses successful stages with matching inputs, settings and outputs.
You can also restore a run's saved arguments with:

```bash
python MetaHopper-unsupervised.py --resume RUN
python MetaHopper-unsupervised.py --resume RUN --annotate bakta --annotation-rank genus -t 24
```

Explicit options supplied with `--resume` override saved arguments. A flag
such as `--checkm` can therefore add an optional stage without rerunning completed
assembly or classification. Use the standalone report command below when only
the HTML needs refreshing.

The parent output directory contains two small status files:

| File | Contents |
| --- | --- |
| `pipeline.log` | Append-only text timeline: step, time, running/completed/reused/failed/skipped state |
| `pipeline_status.json` | Current step, overall run status and the latest state of each step |

For example, `tail -n 20 RUN/pipeline.log` shows recent progress while a run is
active. Detailed tool logs remain in `logs/`; successful output metadata and
settings are retained under `work/checkpoints/`.

Reuse covers QC, assembly, Prodigal, Tiara, DIAMOND, taxonomy voting, coverage/read
pool mapping, preliminary bins/ordination, each reassembly candidate, consolidated
final-bin work, CheckM, inspection and Bakta's per-bin cache. Failed or interrupted
steps retry. A failed reassembly preserves its recruited reads for retry; pools
already removed after completed candidates do not trigger remapping. Missing
pools needed by unfinished candidates are regenerated. The HTML is always rebuilt.

Older runs can reuse compatible success checkpoints. A saved completed
`run.json` plus the required outputs can also verify older binning/final-bin and
CheckM stages that did not have individual checkpoints. Plain output directories
and free-text tool logs alone are not treated as proof of success. Stages without
a verifiable completion record rerun once and receive the new records.

To recompute all **enabled** stages, bypassing completion and per-bin caches:

```bash
python MetaHopper-unsupervised.py --resume RUN --force-overwrite
```

The flag applies only to that invocation. Input checks use paths, sizes and
nanosecond modification times, plus relevant settings and database/version
metadata; large FASTQs/databases are not hashed in full. Bakta additionally hashes
bin FASTAs. If files or software were edited in place while preserving those
identifiers, use `--force-overwrite`.
