# Build cross-platform Python sdist + wheel (embeds compiled static_ui + licenses; zero Node runtime needed by end users)
$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent $PSScriptRoot
Set-Location $Root

Write-Host "1. Installing & building static React + Mol* frontend bundle..." -ForegroundColor Cyan
Set-Location "$Root\web"
npm ci
if ($LASTEXITCODE -ne 0) { throw "npm ci failed with exit code $LASTEXITCODE" }
npm run build
if ($LASTEXITCODE -ne 0) { throw "npm run build failed with exit code $LASTEXITCODE" }

Write-Host "2. Collecting verbatim third-party frontend licenses..." -ForegroundColor Cyan
Set-Location $Root
python packaging\collect_third_party_notices.py
if ($LASTEXITCODE -ne 0) { throw "collect_third_party_notices.py failed with exit code $LASTEXITCODE" }

Write-Host "3. Building Python sdist and wheel..." -ForegroundColor Cyan
python -m build --sdist --wheel
if ($LASTEXITCODE -ne 0) { throw "python -m build failed with exit code $LASTEXITCODE" }

Write-Host "Release artifacts ready under $Root\dist\" -ForegroundColor Green
Get-ChildItem "$Root\dist\*" | Select-Object Name, @{N='MB';E={[math]::Round($_.Length/1MB,2)}}
