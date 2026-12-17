# AgBioData MCP Docker image (spec 016)
#
# The image runs the MCP server on stdio. An MCP client starts it and talks
# to it over stdin/stdout; it does not listen on a port. Keep stdin open (-i):
#
#   docker build -t agbiodata-mcp .
#   docker run -i --rm agbiodata-mcp
#
# Claude Desktop / Claude Code config:
#   {"command": "docker", "args": ["run", "-i", "--rm", "agbiodata-mcp"]}
#
# There is no HEALTHCHECK: the server is a short-lived stdio process, and a
# health check that probes upstream databases would add bot-like traffic.

# ==============================================================================
# Stage 1: build a virtual environment with the package installed
# ==============================================================================
FROM python:3.11-slim AS builder

WORKDIR /build
COPY pyproject.toml README.md main.py mcp_server.py ./
COPY src/ ./src/

RUN python -m venv /opt/venv
ENV PATH="/opt/venv/bin:$PATH"
# The MCP server only; the REST API extra is switched off (spec 015).
RUN pip install --no-cache-dir --upgrade pip && \
    pip install --no-cache-dir . && \
    pip uninstall -y setuptools

# ==============================================================================
# Stage 2: development image (runs the offline test suite)
#   docker build --target development -t agbiodata-mcp:dev .
# ==============================================================================
FROM python:3.11-slim AS development

WORKDIR /app
COPY . .
RUN pip install --no-cache-dir --upgrade pip && \
    pip install --no-cache-dir -e ".[dev]"

CMD ["pytest", "-q"]

# ==============================================================================
# Stage 3: runtime image (last, so it is what a plain `docker build` gives)
# ==============================================================================
FROM python:3.11-slim AS production

LABEL org.opencontainers.image.title="agbiodata-mcp" \
      org.opencontainers.image.description="MCP server (stdio) for agricultural biology databases" \
      org.opencontainers.image.source="https://github.com/adamjohnwright/agbiodata-mcp"

RUN groupadd -r agbiodata && useradd -r -g agbiodata agbiodata

# The installed package is all the server needs; no source tree is copied.
COPY --from=builder /opt/venv /opt/venv
ENV PATH="/opt/venv/bin:$PATH" \
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1

WORKDIR /home/agbiodata
USER agbiodata

ENTRYPOINT ["agbiodata-mcp"]
