# Security Policy

## Local-First Security Architecture

FigMOL is designed for researchers handling unpublished macromolecular sequences and structures:

1. **Loopback-Only Local Server**: FastAPI binds strictly to `127.0.0.1` and enforces `TrustedHostMiddleware` (`127.0.0.1` / `localhost`) to block DNS rebinding attacks.
2. **Per-Session Token Authentication**: Every `/api/*` data/mutation endpoint (except minimal `/api/health`) requires a random per-process session token via the `X-FigMOL-Token` header (compared in constant time on UTF-8 bytes via `secrets.compare_digest`). Browser-loaded structure streams (`/api/structure/{sha_prefix}.cif` and `/api/aligned/{filename}`) and the `/ws` WebSocket also accept the token via `?token=`.
3. **Zero Cloud Upload of Local Coordinates**: Local `.cif`/`.pdb` files are parsed and rendered entirely locally. Outbound network calls occur **only** when a user explicitly requests a public 4-character PDB ID or `AF-<UniProt>` ID, and can be disabled completely via `--offline` or `FIGMOL_OFFLINE=1`.
4. **Output Path Hardening**: Both MCP `render_figure` and HTTP `/api/export-repro` validate output directories (blocking OS system/credential directories) and enforce strict `[A-Za-z0-9._-]` filename stems with resolved path containment checks to prevent path traversal (`../`).
5. **Browser Sandbox Preserved**: Headless Chromium/Edge launches with `chromium_sandbox=True` by default (`FIGMOL_NO_SANDBOX=1` opt-out only for restricted Linux containers).
6. **Read-Only External Catalogs**: Optional local modification SQLite databases are opened strictly via SQLite URI `mode=ro`.
7. **MCP HTTP Transport Notice**: `figmol mcp serve --transport streamable-http` is intended for local loopback use only and does not implement external network authentication; use default `--transport stdio` for desktop AI Agent clients (WorkBuddy, Claude, Cursor).

## Supported Versions

| Version | Supported |
| :--- | :---: |
| `0.5.x` | Yes |
| `0.4.x` | Yes |
| `< 0.4` | No |

## Reporting a Vulnerability

Please **do not** open a public GitHub issue for security vulnerabilities.
Instead, use GitHub **Private Vulnerability Reporting** (Repository → Security → Advisories → *Report a vulnerability*) with reproduction steps and affected versions. We aim to acknowledge reports within 72 hours and ship a fix promptly.
