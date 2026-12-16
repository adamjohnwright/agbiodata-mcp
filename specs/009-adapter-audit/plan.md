# Plan: Adapter audit

- Keep every client module (maintainer decision). Add `INACTIVE_DATABASES`
  and `inactive_reason()` to `database_adapter.py`; `_get_adapter_type`
  returns UNKNOWN for inactive types unless listed in `AGBIODATA_ENABLE`.
- Phytozome `get_gene`: raise instead of returning a placeholder.
- The MPC-era generic adapters `intermine.py`/`brapi.py` (simulation mode by
  default) are unused; left as they are and noted for a later cleanup.
- Constitution: I (no invented data), IV (fail soft with a reason),
  VI (simplicity: one dict and one env var).
