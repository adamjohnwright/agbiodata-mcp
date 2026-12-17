# Spec 016: Docker image and packaging that work

**Status**: Implemented · **Origin**: periodic review 2026-12-17, findings 2, 10, 14, 17, 20 (setup.py)

## Problem

The Docker image's default command ran one health pass (calling five
upstreams, one of them switched off) and exited; `docker-compose up` with
`restart: unless-stopped` repeated that indefinitely, and the HEALTHCHECK
probed the same upstreams every 30 s. Nothing listened on the documented port.
Compose set environment variables nothing reads and started an unused Redis.
The build context had no `.dockerignore`. CI only ever tested an editable
install, so a packaging mistake would go unnoticed.

## Requirements

- **FR-1** `docker build -t agbiodata-mcp .` then `docker run -i --rm
  agbiodata-mcp` serves the MCP tools over stdio, as a non-root user, with no
  source tree in the image.
- **FR-2** No health check, restart policy or default command that contacts
  upstreams on a timer or in a loop.
- **FR-3** Compose describes running the server per session (`run --rm -T`)
  and the test image; no unused services or settings.
- **FR-4** CI installs the package non-editable into a fresh venv and builds
  the image, and checks both answer initialize + tools/list with every tool
  and clean stdout, with no network for the image.
- **FR-5** A test fails if a package under `src/` is missing from the
  explicit setuptools package list.
- **FR-6** `agbiodata-mcp api|web` give a clear message (not a traceback) when
  the API extra or the demo file is missing (after spec 015's opt-in check).

## Out of scope

Renaming the top-level `src` package (installs as `src`, collision risk):
large, touches every import; recorded in the review as deferred.
