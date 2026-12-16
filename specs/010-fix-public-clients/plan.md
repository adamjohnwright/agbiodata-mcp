# Plan: Fix public-API clients

Probe each API by hand (a few requests, polite UA) to learn the real request
and response shapes, then make the smallest client change:

- FAANG: `_search/` path, size/from as URL params, `_record_source()` for
  the get-by-id envelope, `_field()` / `(x or {})` for null or string fields.
- WheatIS: `query` param; parse `content` / `totalElements`; trim to page_size;
  join species lists.
- Tripal: `_content_endpoint()` translation in `_make_request` (one place, not
  30 call sites); raise on `{"error": ...}`; page + 1; parse Hydra content
  types; entity number as feature_id.
- Crop Ontology: real ID table; lookup generated from it; parse `/ontos_stats`;
  remove static fallbacks; require ontology_id for search; polite retry policy.

Constitution: I (real data, no static fallback as live), IV (errors surface),
spec 007 politeness.
