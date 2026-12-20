# Share a portable report

## Share the curation report

Send `metahopper_report.html`. Open it in a browser and export saved bins before closing it.

## One-shot portable ZIP

Extract `metahopper_portable.zip` and open the HTML inside.

## Create or refresh the ZIP

```bash
python "$HOME/bin/MetaHopper/helper_scripts/metahopper_report.py" -i /path/to/RUN
```

## What is included?

Saved results, FASTAs, graphs and annotations; not raw reads or databases.

## Opening and exporting locally

Keep the extracted folder intact and select **Open companion folder** when needed.

## Compression

The ZIP is not a resumable analysis backup.
