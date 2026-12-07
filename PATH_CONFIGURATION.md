# Path configuration

These ten scripts are the June 2026 manuscript analysis versions. Run from the repository root. Set `BIGMOUTH_DATA_DIR` to your authorized local data directory (default: `data`). The original relative directory structure is preserved: `Results/derived_data`, `Results/figures`, `Results/qc`, and `Results/robustness_analyses`. The source workbook is expected at the data root under its original filename. Keep all input and output data outside public version control.

```r
Sys.setenv(BIGMOUTH_DATA_DIR = "/path/to/authorized/data")
Sys.setenv(BIGMOUTH_SITE_MAP = "/path/to/private/site_to_state.csv")
```

The socioeconomic analysis requires an authorized private CSV with columns `institution,state_abbr`, one row per institution. No actual mapping is included. It also requires access to the Census API as in the original script. Do not commit the mapping, credentials, raw or derived data, QC files, or generated results without authorization. The scripts were not executed against the restricted data.
