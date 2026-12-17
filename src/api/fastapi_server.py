"""
FastAPI REST API for AgBioData MCP: SWITCHED OFF and unsupported (spec 015).

The periodic review of 2026-12-17 found invented enrichment statistics, a
bypassable rate limit, impolite BLAST polling and no tests. The app refuses
to start, and answers 503 to every request, unless
AGBIODATA_ENABLE_UNSUPPORTED=1 is set; /enrichment and /blast answer 410
even then. The code is kept. Use the MCP server (mcp_server.py) instead.
"""

import logging
import os
import secrets
import time
from collections.abc import AsyncIterator
from contextlib import asynccontextmanager
from datetime import datetime
from enum import Enum
from typing import List, Optional

from fastapi import Depends, FastAPI, Header, HTTPException, Query, Request, status
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
from pydantic import BaseModel, Field, field_validator

# Configure logging
log_format = os.environ.get("LOG_FORMAT", "json")
if log_format == "json":
    logging.basicConfig(
        level=os.environ.get("LOG_LEVEL", "INFO"),
        format='{"timestamp":"%(asctime)s","level":"%(levelname)s","logger":"%(name)s","message":"%(message)s"}',
    )
else:
    logging.basicConfig(
        level=os.environ.get("LOG_LEVEL", "INFO"),
        format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
    )
logger = logging.getLogger(__name__)


# =============================================================================
# Pydantic Models (Request/Response Schemas)
# =============================================================================


class HealthStatus(str, Enum):
    healthy = "healthy"
    degraded = "degraded"
    unhealthy = "unhealthy"


class ServiceHealth(BaseModel):
    """Health status of a single service."""

    name: str
    healthy: bool
    latency_ms: Optional[float] = None
    message: Optional[str] = None
    error: Optional[str] = None


class SystemHealthResponse(BaseModel):
    """System health response."""

    status: HealthStatus
    healthy_services: int
    total_services: int
    services: List[ServiceHealth]
    timestamp: datetime = Field(default_factory=datetime.now)


class DatabaseInfo(BaseModel):
    """Database information."""

    name: str
    enabled: bool
    has_real_api: bool
    description: Optional[str] = None


class DatabaseListResponse(BaseModel):
    """Response for database list endpoint."""

    databases: List[DatabaseInfo]
    total: int


class GeneIDList(BaseModel):
    """Request model for gene ID list."""

    gene_ids: List[str] = Field(..., min_length=1, max_length=1000)

    @field_validator("gene_ids")
    @classmethod
    def validate_gene_ids(cls, ids):
        for v in ids:
            if not v or len(v) > 200:
                raise ValueError("Invalid gene ID")
        return [v.strip() for v in ids]


class EnrichmentRequest(BaseModel):
    """Request model for GO enrichment analysis."""

    gene_ids: List[str] = Field(
        ..., min_length=1, max_length=1000, description="List of gene identifiers"
    )
    databases: Optional[List[str]] = Field(None, description="Databases to query (None = all)")
    enrichment_type: str = Field("go_bp", description="Type: go_bp, go_mf, go_cc, pathway")
    p_value_threshold: float = Field(0.05, ge=0, le=1, description="P-value threshold")
    min_gene_count: int = Field(2, ge=1, le=100, description="Minimum genes per term")


class EnrichmentTerm(BaseModel):
    """Enriched term result."""

    term_id: str
    term_name: str
    p_value: float
    adjusted_p_value: float
    gene_count: int
    fold_enrichment: float
    databases: Optional[List[str]] = None


class EnrichmentResponse(BaseModel):
    """Response for enrichment analysis."""

    query_id: str
    enrichment_type: str
    databases_queried: List[str]
    databases_with_results: List[str]
    top_terms: List[EnrichmentTerm]
    total_enriched_terms: int
    terms_in_multiple_dbs: int


class BlastRequest(BaseModel):
    """Request model for BLAST search."""

    sequence: str = Field(..., min_length=10, max_length=100000, description="Query sequence")
    program: str = Field(
        "blastp", description="BLAST program: blastn, blastp, blastx, tblastn, tblastx"
    )
    database: Optional[str] = Field(None, description="Target database (None = NCBI)")
    evalue: float = Field(1e-5, gt=0, description="E-value threshold")
    max_hits: int = Field(50, ge=1, le=500, description="Maximum hits to return")

    @field_validator("program")
    @classmethod
    def validate_program(cls, v):
        allowed = {"blastn", "blastp", "blastx", "tblastn", "tblastx"}
        if v.lower() not in allowed:
            raise ValueError(f"Invalid program. Allowed: {allowed}")
        return v.lower()

    @field_validator("sequence")
    @classmethod
    def validate_sequence(cls, v):
        # Remove whitespace
        v = "".join(v.split()).upper()
        # Basic validation
        valid_chars = set("ACDEFGHIKLMNPQRSTVWYBZXJUO*-ACGTUN")
        if not all(c in valid_chars for c in v):
            raise ValueError("Sequence contains invalid characters")
        return v


class BlastHit(BaseModel):
    """BLAST hit result."""

    subject_id: str
    subject_description: str
    identity: float
    evalue: float
    bit_score: float
    organism: Optional[str] = None
    database: str


class BlastResponse(BaseModel):
    """Response for BLAST search."""

    query_id: str
    program: str
    databases_queried: List[str]
    total_hits: int
    best_evalue: Optional[float] = None
    top_hits: List[BlastHit]


class GeneInfo(BaseModel):
    """Gene information."""

    gene_id: str
    symbol: Optional[str] = None
    name: Optional[str] = None
    description: Optional[str] = None
    organism: Optional[str] = None
    source_database: str


class GeneSearchResponse(BaseModel):
    """Response for gene search."""

    query: str
    database: str
    genes: List[GeneInfo]
    total: int


class GOTerm(BaseModel):
    """GO term annotation."""

    go_id: str
    term_name: str
    namespace: Optional[str] = None
    evidence_code: Optional[str] = None


class GeneAnnotationsResponse(BaseModel):
    """Response for gene annotations."""

    gene_id: str
    database: str
    go_terms: List[GOTerm]
    total_go_terms: int


class ErrorResponse(BaseModel):
    """Error response model."""

    error: str
    detail: Optional[str] = None
    status_code: int


# =============================================================================
# FastAPI Application
# =============================================================================


@asynccontextmanager
async def _lifespan(_app: FastAPI) -> AsyncIterator[None]:
    """Refuse to serve unless the user opted in (spec 015)."""
    from src.unsupported import require

    require("REST API (src/api)")
    yield


SWITCHED_OFF = {
    "/enrichment": (
        "GO enrichment is switched off: its p-values and fold enrichment were "
        "not computed from real data (periodic review 2026-12-17, finding 1)."
    ),
    "/blast": (
        "BLAST is switched off: it polled NCBI far more often than NCBI allows "
        "(periodic review 2026-12-17, finding 3)."
    ),
}


app = FastAPI(
    lifespan=_lifespan,
    title="AgBioData MCP API",
    description=(
        "Switched off and unsupported (spec 015): starts only with "
        "AGBIODATA_ENABLE_UNSUPPORTED=1; /enrichment and /blast answer 410. "
        "Use the MCP server instead."
    ),
    version="1.0.0",
    docs_url="/docs",
    redoc_url="/redoc",
    openapi_url="/openapi.json",
)

# Import middleware components
try:
    from .middleware import (
        LoggingMetricsMiddleware,
        RateLimitConfig,
        RateLimiter,
        RateLimitMiddleware,
        StructuredLogger,
        get_api_key_manager,
        get_metrics_collector,
    )

    HAS_MIDDLEWARE = True
except ImportError:
    try:
        from middleware import (
            LoggingMetricsMiddleware,
            RateLimitConfig,
            RateLimiter,
            RateLimitMiddleware,
            StructuredLogger,
            get_api_key_manager,
            get_metrics_collector,
        )

        HAS_MIDDLEWARE = True
    except ImportError:
        HAS_MIDDLEWARE = False
        logger.warning("Middleware module not found, using basic middleware")

# CORS middleware
app.add_middleware(
    CORSMiddleware,
    allow_origins=os.environ.get("CORS_ORIGINS", "*").split(","),
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# Add production middleware if available
if HAS_MIDDLEWARE:
    # Configure rate limiter based on environment
    env = os.environ.get("AGBIODATA_ENV", "development")
    if env == "production":
        rate_limiter = RateLimiter(
            default_config=RateLimitConfig(
                requests_per_minute=60,
                requests_per_hour=500,
                burst_size=10,
            ),
            authenticated_config=RateLimitConfig(
                requests_per_minute=300,
                requests_per_hour=5000,
                burst_size=50,
            ),
        )
    else:
        # More permissive for development
        rate_limiter = RateLimiter(
            default_config=RateLimitConfig(
                requests_per_minute=200,
                requests_per_hour=2000,
                burst_size=30,
            ),
            authenticated_config=RateLimitConfig(
                requests_per_minute=1000,
                requests_per_hour=10000,
                burst_size=100,
            ),
        )

    # Add rate limiting middleware
    enable_rate_limiting = os.environ.get("ENABLE_RATE_LIMITING", "true").lower() == "true"
    if enable_rate_limiting:
        app.add_middleware(RateLimitMiddleware, rate_limiter=rate_limiter)

    # Add logging/metrics middleware
    app.add_middleware(
        LoggingMetricsMiddleware,
        structured_logger=StructuredLogger(log_format=log_format),
    )
else:
    # Fallback basic middleware
    @app.middleware("http")
    async def log_requests(request: Request, call_next):
        """Log all requests with timing."""
        start_time = time.time()
        request_id = secrets.token_hex(8)
        logger.info(f"[{request_id}] {request.method} {request.url.path}")
        response = await call_next(request)
        duration = (time.time() - start_time) * 1000
        logger.info(f"[{request_id}] {response.status_code} ({duration:.2f}ms)")
        response.headers["X-Request-ID"] = request_id
        response.headers["X-Response-Time"] = f"{duration:.2f}ms"
        return response


# Outermost middleware (added last): refuse every request unless opted in,
# even when lifespan is skipped or the app is mounted elsewhere (spec 015).
from src.api._guard import OptInGuard  # noqa: E402

app.add_middleware(OptInGuard, component="REST API (src/api)")


# =============================================================================
# Dependencies
# =============================================================================


async def verify_api_key(x_api_key: Optional[str] = Header(None)):
    """Verify API key for protected endpoints."""
    if x_api_key is None:
        raise HTTPException(
            status_code=status.HTTP_401_UNAUTHORIZED,
            detail="API key required. Pass it in the X-API-Key header.",
        )

    if HAS_MIDDLEWARE:
        key_manager = get_api_key_manager()
        key_info = key_manager.validate_key(x_api_key)
        if key_info:
            return {"name": key_info.name, "scopes": key_info.scopes}
    else:
        # Fallback for demo key
        if x_api_key == "demo-api-key-12345":
            return {"name": "Demo User", "scopes": ["read", "enrichment", "blast"]}

    raise HTTPException(
        status_code=status.HTTP_403_FORBIDDEN,
        detail="Invalid API key",
    )


async def optional_api_key(x_api_key: Optional[str] = Header(None)):
    """Optional API key verification."""
    if x_api_key:
        if HAS_MIDDLEWARE:
            key_manager = get_api_key_manager()
            key_info = key_manager.validate_key(x_api_key)
            if key_info:
                return {"name": key_info.name, "scopes": key_info.scopes}
        else:
            # Fallback for demo key
            if x_api_key == "demo-api-key-12345":
                return {"name": "Demo User", "scopes": ["read", "enrichment", "blast"]}
    return None


def require_scope(scope: str):
    """Dependency factory to require a specific scope."""

    async def check_scope(api_key: dict = Depends(verify_api_key)):
        if scope not in api_key.get("scopes", []):
            raise HTTPException(
                status_code=status.HTTP_403_FORBIDDEN,
                detail=f"API key does not have required scope: {scope}",
            )
        return api_key

    return check_scope


# =============================================================================
# Health Endpoints
# =============================================================================


@app.get("/", tags=["General"])
async def root():
    """API root - basic info."""
    return {
        "name": "AgBioData MCP API",
        "version": "1.0.0",
        "docs": "/docs",
        "health": "/health",
    }


@app.get("/health", response_model=SystemHealthResponse, tags=["Health"])
async def health_check():
    """
    Check system health.

    Returns the health status of all connected databases and services.
    """
    try:
        import os
        import sys

        sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))
        from health import get_health_checker

        checker = get_health_checker()
        health = checker.check_all()

        return SystemHealthResponse(
            status=HealthStatus(health.state.value),
            healthy_services=health.healthy_services,
            total_services=health.total_services,
            services=[
                ServiceHealth(
                    name=s.name,
                    healthy=s.healthy,
                    latency_ms=s.latency_ms,
                    message=s.message,
                    error=s.error,
                )
                for s in health.services
            ],
        )
    except Exception as e:
        logger.error(f"Health check failed: {e}")
        return SystemHealthResponse(
            status=HealthStatus.unhealthy,
            healthy_services=0,
            total_services=0,
            services=[],
        )


@app.get("/health/live", tags=["Health"])
async def liveness():
    """Kubernetes liveness probe."""
    return {"status": "alive"}


@app.get("/health/ready", tags=["Health"])
async def readiness():
    """Kubernetes readiness probe."""
    # Check if at least one database is available
    try:
        import os
        import sys

        sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))
        from health import get_health_checker

        checker = get_health_checker()
        health = checker.check_all()

        if health.healthy_services > 0:
            return {"status": "ready", "healthy_services": health.healthy_services}
        else:
            raise HTTPException(status_code=503, detail="No healthy services")
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=503, detail=str(e))


@app.get("/metrics", tags=["Health"])
async def metrics(api_key: dict = Depends(verify_api_key)):
    """
    Get API metrics in JSON format.

    Returns request counts, latencies, and error rates.
    Requires API key authentication.
    """
    if HAS_MIDDLEWARE:
        collector = get_metrics_collector()
        return collector.get_metrics()
    else:
        return {
            "error": "Metrics collection not available",
            "detail": "Middleware module not loaded",
        }


@app.get("/metrics/prometheus", tags=["Health"], include_in_schema=False)
async def metrics_prometheus():
    """
    Get API metrics in Prometheus format.

    Returns metrics in text/plain format compatible with Prometheus scraping.
    No authentication required for Prometheus scraper access.
    """
    from fastapi.responses import PlainTextResponse

    try:
        import os
        import sys

        sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))
        from metrics import get_metrics_registry

        registry = get_metrics_registry()
        registry.collect_system_metrics()
        content = registry.to_prometheus()
        return PlainTextResponse(content=content, media_type="text/plain; charset=utf-8")
    except ImportError:
        # Fallback to basic metrics
        basic_metrics = """# HELP agbiodata_up Application is up
# TYPE agbiodata_up gauge
agbiodata_up 1
"""
        return PlainTextResponse(content=basic_metrics, media_type="text/plain; charset=utf-8")


# =============================================================================
# Database Endpoints
# =============================================================================


@app.get("/databases", response_model=DatabaseListResponse, tags=["Databases"])
async def list_databases():
    """
    List available databases.

    Returns all databases that can be queried, including their status.
    """
    try:
        # Try multiple import paths for different execution contexts
        try:
            from src.adapters.database_adapter import DATABASE_ADAPTERS, DatabaseType
        except ImportError:
            import os
            import sys

            adapters_path = os.path.join(os.path.dirname(os.path.dirname(__file__)), "adapters")
            if adapters_path not in sys.path:
                sys.path.insert(0, adapters_path)
            from database_adapter import DATABASE_ADAPTERS, DatabaseType

        databases = []
        for name, adapter_type in DATABASE_ADAPTERS.items():
            databases.append(
                DatabaseInfo(
                    name=name,
                    enabled=adapter_type != DatabaseType.UNKNOWN,
                    has_real_api=adapter_type != DatabaseType.UNKNOWN,
                    description=(
                        f"Connected via {adapter_type.value}"
                        if adapter_type != DatabaseType.UNKNOWN
                        else "No API client"
                    ),
                )
            )

        return DatabaseListResponse(
            databases=databases,
            total=len(databases),
        )
    except Exception as e:
        logger.error(f"Failed to list databases: {e}")
        # Return basic list
        return DatabaseListResponse(
            databases=[
                DatabaseInfo(name="ensembl", enabled=True, has_real_api=True),
                DatabaseInfo(name="uniprot", enabled=True, has_real_api=True),
                DatabaseInfo(name="ncbi", enabled=True, has_real_api=True),
            ],
            total=3,
        )


# =============================================================================
# Gene Endpoints
# =============================================================================


@app.get("/genes/search", response_model=GeneSearchResponse, tags=["Genes"])
async def search_genes(
    query: str = Query(..., min_length=2, description="Search query"),
    database: str = Query("ensembl", description="Database to search"),
    organism: Optional[str] = Query(None, description="Organism filter"),
    limit: int = Query(10, ge=1, le=100, description="Maximum results"),
):
    """
    Search for genes by keyword.

    Searches the specified database for genes matching the query.
    """
    try:
        import os
        import sys

        sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))

        # Use real adapter
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(__file__)), "adapters"))
        from database_adapter import get_database_adapter

        with get_database_adapter() as adapter:
            genes = adapter.search_genes(query, database, organism, limit)

            return GeneSearchResponse(
                query=query,
                database=database,
                genes=[
                    GeneInfo(
                        gene_id=g.gene_id,
                        symbol=g.symbol,
                        name=g.name,
                        description=g.description,
                        organism=g.organism,
                        source_database=g.source_database or database,
                    )
                    for g in genes
                ],
                total=len(genes),
            )
    except Exception as e:
        logger.error(f"Gene search failed: {e}")
        raise HTTPException(status_code=500, detail=str(e))


@app.get("/genes/{gene_id}/annotations", response_model=GeneAnnotationsResponse, tags=["Genes"])
async def get_gene_annotations(
    gene_id: str,
    database: str = Query("ensembl", description="Database to query"),
):
    """
    Get GO annotations for a gene.

    Returns all GO term annotations for the specified gene.
    """
    try:
        import os
        import sys

        sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(__file__)), "adapters"))
        from database_adapter import get_database_adapter

        with get_database_adapter() as adapter:
            go_terms = adapter.get_go_terms(gene_id, database)

            return GeneAnnotationsResponse(
                gene_id=gene_id,
                database=database,
                go_terms=[
                    GOTerm(
                        go_id=go.go_id,
                        term_name=go.term_name,
                        namespace=go.namespace,
                        evidence_code=go.evidence_code,
                    )
                    for go in go_terms
                ],
                total_go_terms=len(go_terms),
            )
    except Exception as e:
        logger.error(f"Failed to get annotations for {gene_id}: {e}")
        raise HTTPException(status_code=500, detail=str(e))


# =============================================================================
# Enrichment Endpoints
# =============================================================================


@app.api_route(
    "/enrichment",
    methods=["GET", "POST", "PUT", "PATCH", "DELETE"],
    status_code=410,
    tags=["Analysis"],
    responses={410: {"description": "Switched off (spec 015)"}},
)
async def run_enrichment_switched_off() -> JSONResponse:
    """Switched off (spec 015); the old handler is kept below, not routed."""
    return JSONResponse(
        status_code=410, content={"success": False, "error": SWITCHED_OFF["/enrichment"]}
    )


async def run_enrichment(
    request: EnrichmentRequest,
    api_key: dict = Depends(optional_api_key),
):
    """
    Run GO enrichment analysis.

    Analyzes a list of genes for enriched GO terms across one or more databases.

    **Note**: This endpoint makes real API calls to external databases and may
    take several seconds to complete.
    """
    try:
        import os
        import sys

        # Try multiple import paths
        try:
            from src.tools.enrichment import EnrichmentType, FederatedEnrichment
            from src.tools.registry import ToolRegistry
        except ImportError:
            sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))
            from tools.enrichment import EnrichmentType, FederatedEnrichment
            from tools.registry import ToolRegistry

        # Map enrichment type
        type_map = {
            "go_bp": EnrichmentType.GO_BIOLOGICAL_PROCESS,
            "go_mf": EnrichmentType.GO_MOLECULAR_FUNCTION,
            "go_cc": EnrichmentType.GO_CELLULAR_COMPONENT,
            "pathway": EnrichmentType.PATHWAY,
        }
        enrichment_type = type_map.get(
            request.enrichment_type, EnrichmentType.GO_BIOLOGICAL_PROCESS
        )

        # Run enrichment
        registry = ToolRegistry()
        enrichment = FederatedEnrichment(registry)

        result = await enrichment.analyze(
            gene_ids=request.gene_ids,
            enrichment_type=enrichment_type,
            databases=request.databases,
            p_value_threshold=request.p_value_threshold,
            min_gene_count=request.min_gene_count,
        )

        return EnrichmentResponse(
            query_id=result.query_id,
            enrichment_type=request.enrichment_type,
            databases_queried=result.databases_queried,
            databases_with_results=result.databases_with_results,
            top_terms=[
                EnrichmentTerm(
                    term_id=t["term_id"],
                    term_name=t["term_name"],
                    p_value=t["combined_p_value"],
                    adjusted_p_value=t["combined_p_value"],  # Simplified
                    gene_count=t["total_genes"],
                    fold_enrichment=1.0,  # Would need to calculate
                    databases=t.get("databases"),
                )
                for t in result.top_terms
            ],
            total_enriched_terms=result.total_enriched_terms,
            terms_in_multiple_dbs=result.terms_in_multiple_dbs,
        )
    except Exception as e:
        logger.error(f"Enrichment analysis failed: {e}")
        raise HTTPException(status_code=500, detail=str(e))


# =============================================================================
# BLAST Endpoints
# =============================================================================


@app.api_route(
    "/blast",
    methods=["GET", "POST", "PUT", "PATCH", "DELETE"],
    status_code=410,
    tags=["Analysis"],
    responses={410: {"description": "Switched off (spec 015)"}},
)
async def run_blast_switched_off() -> JSONResponse:
    """Switched off (spec 015); the old handler is kept below, not routed."""
    return JSONResponse(
        status_code=410, content={"success": False, "error": SWITCHED_OFF["/blast"]}
    )


async def run_blast(
    request: BlastRequest,
    api_key: dict = Depends(optional_api_key),
):
    """
    Run BLAST sequence search.

    Searches for similar sequences in NCBI or specified database.

    **Note**: BLAST searches can take 30-120 seconds to complete as they
    submit jobs to NCBI's servers.
    """
    try:
        import os
        import sys

        # Try multiple import paths
        try:
            from src.tools.blast import BlastDatabase, BlastProgram, FederatedBLAST
            from src.tools.registry import ToolRegistry
        except ImportError:
            sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))
            from tools.blast import BlastDatabase, BlastProgram, FederatedBLAST
            from tools.registry import ToolRegistry

        # Map program
        program_map = {
            "blastn": BlastProgram.BLASTN,
            "blastp": BlastProgram.BLASTP,
            "blastx": BlastProgram.BLASTX,
            "tblastn": BlastProgram.TBLASTN,
            "tblastx": BlastProgram.TBLASTX,
        }
        program = program_map.get(request.program, BlastProgram.BLASTP)

        # Run BLAST
        registry = ToolRegistry()
        blast = FederatedBLAST(registry)

        # Use NCBI by default
        databases = [request.database] if request.database else ["NCBI"]

        # Auto-select database type based on program
        from src.tools.blast import BlastDatabase

        if program in [BlastProgram.BLASTP, BlastProgram.BLASTX]:
            db_type = BlastDatabase.PROTEIN
        elif program in [BlastProgram.BLASTN]:
            db_type = BlastDatabase.GENOME
        else:
            db_type = BlastDatabase.PROTEIN  # Default for tblastn, tblastx

        result = await blast.search(
            query_sequence=request.sequence,
            program=program,
            db_type=db_type,
            databases=databases,
            evalue_threshold=request.evalue,
            max_hits_per_db=request.max_hits,
        )

        return BlastResponse(
            query_id=result.query_id,
            program=request.program,
            databases_queried=result.databases_queried,
            total_hits=result.total_hits,
            best_evalue=result.best_evalue if result.best_evalue != float("inf") else None,
            top_hits=[
                BlastHit(
                    subject_id=h.subject_id,
                    subject_description=h.subject_description,
                    identity=h.identity,
                    evalue=h.evalue,
                    bit_score=h.bit_score,
                    organism=h.organism,
                    database=h.database,
                )
                for h in result.top_hits[: request.max_hits]
            ],
        )
    except Exception as e:
        logger.error(f"BLAST search failed: {e}")
        raise HTTPException(status_code=500, detail=str(e))


# =============================================================================
# Error Handlers
# =============================================================================


@app.exception_handler(HTTPException)
async def http_exception_handler(request: Request, exc: HTTPException):
    return JSONResponse(
        status_code=exc.status_code,
        content=ErrorResponse(
            error=exc.detail,
            status_code=exc.status_code,
        ).dict(),
    )


@app.exception_handler(Exception)
async def general_exception_handler(request: Request, exc: Exception):
    logger.error(f"Unhandled exception: {exc}")
    return JSONResponse(
        status_code=500,
        content=ErrorResponse(
            error="Internal server error",
            detail=str(exc),
            status_code=500,
        ).dict(),
    )


# =============================================================================
# CLI Entry Point
# =============================================================================


def main():
    """Run the server (only when opted in, spec 015)."""
    import sys

    import uvicorn

    from src.unsupported import UnsupportedComponentError, require

    try:
        require("REST API (src/api)")
    except UnsupportedComponentError as e:
        sys.exit(str(e))

    # Get configuration
    # Localhost unless HOST says otherwise (containers set HOST=0.0.0.0).
    host = os.environ.get("HOST", "127.0.0.1")
    port = int(os.environ.get("PORT", 8000))
    reload = os.environ.get("RELOAD", "false").lower() == "true"

    print(f"Starting AgBioData MCP API server on http://{host}:{port}")
    print(f"API documentation available at http://{host}:{port}/docs")

    uvicorn.run(
        "src.api.fastapi_server:app",
        host=host,
        port=port,
        reload=reload,
        log_level="info",
    )


if __name__ == "__main__":
    import os

    main()
