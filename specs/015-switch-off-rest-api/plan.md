# Plan: Spec 015

- `src/unsupported.py`: `ENV_VAR`, `enabled()` (exactly "1"), `require(component)`
  raising `UnsupportedComponentError`.
- `main.py`: for `api`/`web`, call `require` first; exit with the message on stderr.
- `web_test_interface.py`: same check in its `__main__` block, plus `OptInGuard`.
- `src/api/fastapi_server.py`: FastAPI `lifespan` calls `require` (fail fast at
  startup), and `src/api/_guard.py`'s `OptInGuard`, the outermost middleware
  of both apps, answers 503 to every request when not opted in (covers
  servers or mounts that skip lifespan). `main()` checks before printing. `/enrichment` and `/blast` routes replaced by
  handlers returning 410; old handlers kept without decorators.
- Tests: env parsing; `main.py api|web` and the demo script exit non-zero with
  the message on stderr; TestClient startup raises without opt-in; with opt-in
  both endpoints answer 410 and make no request.
