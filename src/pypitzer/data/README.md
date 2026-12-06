# Runtime thermodynamic database

`parameters-v2026.1.sqlite` is the curated runtime snapshot extracted from the
private reference implementation for PyPitzer 2.0.0. It contains 96 binary
records, 123 ternary records, and 70 reaction records. Runtime code opens it in
SQLite `mode=ro` with `PRAGMA query_only = ON`.

- Database version: `2026.1`
- SHA-256: `13a5c8ac3d6323218898ca85758f3ff67ba3235cd90148c492e4abf7aae2eadf`

The active runtime snapshot is `parameters-v2026.1-phreeqc.sqlite`. It
extends the original with a benchmark subset of the USGS PHREEQC
`pitzer.dat` for temperatures above 25 °C through a provisional 200 °C cap.
The cap is an import policy, not a validation range for every record.
Imported rows record the input file's SHA-256 in their reference fields.
The import script in `scripts/import_phreeqc_pitzer.py` takes a writable
copy of the original SQLite file and the source `pitzer.dat`.
