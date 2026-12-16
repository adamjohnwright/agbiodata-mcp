# AgBioData MCP Docker Image
#
# Multi-stage build for optimized production image
#
# Build:
#   docker build -t agbiodata-mcp .
#
# Run:
#   docker run -p 8000:8000 agbiodata-mcp
#
# With environment variables:
#   docker run -e NCBI_API_KEY=your_key -e AGBIODATA_ENV=production agbiodata-mcp

# ==============================================================================
# Stage 1: Builder
# ==============================================================================
FROM python:3.11-slim as builder

WORKDIR /app

# Install build dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    gcc \
    libffi-dev \
    && rm -rf /var/lib/apt/lists/*

# Copy project metadata and code needed to install dependencies
COPY pyproject.toml README.md main.py mcp_server.py ./
COPY src/ ./src/

# Create virtual environment and install dependencies
RUN python -m venv /opt/venv
ENV PATH="/opt/venv/bin:$PATH"

RUN pip install --no-cache-dir --upgrade pip && \
    pip install --no-cache-dir ".[api]"

# ==============================================================================
# Stage 2: Production Image
# ==============================================================================
FROM python:3.11-slim as production

# Labels
LABEL maintainer="AgBioData Consortium"
LABEL description="AgBioData MCP server and REST API"
LABEL version="1.0.0"

# Create non-root user for security
RUN groupadd -r agbiodata && useradd -r -g agbiodata agbiodata

WORKDIR /app

# Copy virtual environment from builder
COPY --from=builder /opt/venv /opt/venv
ENV PATH="/opt/venv/bin:$PATH"

# Copy application code
COPY src/ ./src/
COPY main.py mcp_server.py ./

# Set ownership
RUN chown -R agbiodata:agbiodata /app

# Switch to non-root user
USER agbiodata

# Environment variables with defaults
ENV AGBIODATA_ENV=production \
    HOST=0.0.0.0 \
    LOG_LEVEL=INFO \
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1

# Health check
HEALTHCHECK --interval=30s --timeout=10s --start-period=5s --retries=3 \
    CMD python -c "from src.health import check_all_services; h = check_all_services(); exit(0 if h.state.value != 'unhealthy' else 1)"

# Expose port (if running as service)
EXPOSE 8000

# Default command: run health check
CMD ["python", "-m", "src.health"]

# ==============================================================================
# Stage 3: Development Image (optional)
# ==============================================================================
FROM production as development

USER root

# Install development dependencies
RUN pip install --no-cache-dir \
    pytest \
    pytest-asyncio \
    pytest-cov \
    black \
    flake8 \
    mypy

# Copy tests
COPY tests/ ./tests/
COPY pyproject.toml ./

# Switch back to non-root user
USER agbiodata

ENV AGBIODATA_ENV=development \
    LOG_LEVEL=DEBUG

# Run tests by default in development
CMD ["pytest", "tests/", "-v"]
