# Launch NEPHROGEN Read-Only FastAPI Backend + Next.js Scientific Explorer locally
# Automatically stops any existing processes listening on ports 8000 or 3000 first.
$ErrorActionPreference = "Stop"
$RepoRoot = Split-Path -Parent $PSScriptRoot

foreach ($port in @(8000, 3000)) {
  $conns = Get-NetTCPConnection -LocalPort $port -State Listen -ErrorAction SilentlyContinue
  if ($conns) {
    $pids = $conns | Select-Object -ExpandProperty OwningProcess -Unique
    foreach ($procId in $pids) {
      Write-Host "Stopping existing process PID $procId on port $port..." -ForegroundColor Yellow
      Stop-Process -Id $procId -Force -ErrorAction SilentlyContinue
    }
  }
}
Start-Sleep -Milliseconds 500

Write-Host "Starting NEPHROGEN Read-Only FastAPI (http://127.0.0.1:8000)..." -ForegroundColor Cyan
Start-Process powershell -ArgumentList @(
  "-NoExit",
  "-Command",
  "Set-Location '$RepoRoot'; & '.\.venv\Scripts\uvicorn.exe' nephrogen.api.app:app --host 127.0.0.1 --port 8000"
)

Write-Host "Starting NEPHROGEN Scientific Explorer (http://127.0.0.1:3000)..." -ForegroundColor Green
Start-Process powershell -ArgumentList @(
  "-NoExit",
  "-Command",
  "Set-Location '$RepoRoot\frontend'; npm run start"
)

Write-Host ""
Write-Host "NEPHROGEN Platform Launching:" -ForegroundColor White
Write-Host "  Explorer UI : http://127.0.0.1:3000" -ForegroundColor Green
Write-Host "  FastAPI Docs: http://127.0.0.1:8000/docs" -ForegroundColor Cyan
