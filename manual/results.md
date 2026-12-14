# Results and troubleshooting

| Output | Contents |
| --- | --- |
| `metahopper_report.html` | Interactive bin review |
| `candidate_bins.json` | Candidate bin memberships |
| `quality/quality.tsv` | QUAST and CheckM metrics |
| `initial/` | Assembly, taxonomy and retained reads |
| `binning/` | Candidate binning results |
| `versions/` | Expansion candidates |
| `metahopper_final_bins.zip` | Chosen FASTAs and downstream results |

Refresh a completed V2 report without rerunning analysis:

```bash
python "$repo/MetaHopperV2.py" --refresh-report Sample01
```

If a run fails, inspect its logs and check the input paths, available resources and configuration. To collect installation diagnostics:

```bash
python "$repo/helper_script/metahopper_diagnostics.py" \
  --name "First Last" --v2 -c "$config"
```

Send the resulting log to your administrator.

For detailed options and troubleshooting, use the [online reference](https://metahopper.readthedocs.io/en/latest/reference/).
