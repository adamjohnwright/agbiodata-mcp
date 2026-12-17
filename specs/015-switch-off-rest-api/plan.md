# Plan: Spec 015

- `src/unsupported.py`: `ENV_VAR`, `enabled()` (exactly "1"), `require(component)`
  raising `UnsupportedComponentError`.
- `main.py`: for `api`/`web`, call `require` first; exit with the message on stderr.
- `web_test_interface.py`: same check in its `__main__` block.
- `src/api/fastapi_server.py`: FastAPI `lifespan` calls `require`, so any ASGI
  server fails at startup. `/enrichment` and `/blast` routes replaced by
  handlers returning 410; old handlers kept without decorators.
- Tests: env parsing; `main.py api|web` and the demo script exit non-zero with
  the message on stderr; TestClient startup raises without opt-in; with opt-in
  both endpoints answer 410 and make no request.
