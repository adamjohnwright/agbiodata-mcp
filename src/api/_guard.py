"""ASGI guard for switched-off apps (spec 015).

The FastAPI lifespan check refuses startup, but some ways of serving an app
skip lifespan (``uvicorn --lifespan off``, mounting inside another app,
servers without lifespan support). This middleware runs on every request
instead: unless the user opted in, every HTTP request gets 503 with the
reason, and websocket connections are closed, before any route runs.
"""

import json

from starlette.types import ASGIApp, Receive, Scope, Send

from src.unsupported import UnsupportedComponentError, enabled, require


class OptInGuard:
    """Answer 503 to every request unless AGBIODATA_ENABLE_UNSUPPORTED=1."""

    def __init__(self, app: ASGIApp, component: str) -> None:
        self.app = app
        self.component = component

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        if scope["type"] in ("http", "websocket") and not enabled():
            if scope["type"] == "websocket":
                await send({"type": "websocket.close", "code": 1008})
                return
            try:
                require(self.component)
            except UnsupportedComponentError as e:
                message = str(e)
            body = json.dumps({"success": False, "error": message}).encode()
            await send(
                {
                    "type": "http.response.start",
                    "status": 503,
                    "headers": [
                        (b"content-type", b"application/json"),
                        (b"content-length", str(len(body)).encode()),
                    ],
                }
            )
            await send({"type": "http.response.body", "body": body})
            return
        await self.app(scope, receive, send)
