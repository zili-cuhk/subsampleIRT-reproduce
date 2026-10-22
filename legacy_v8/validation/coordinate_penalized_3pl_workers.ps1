$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
Set-Location -LiteralPath $root

while (Get-CimInstance Win32_Process | Where-Object {
    $_.Name -match '^R(script)?(.exe)?$' -and
    $_.CommandLine -match 'run_penalized_3pl_formal_200[.]R'
  }) {
  Start-Sleep -Seconds 30
}

& Rscript validation\combine_penalized_3pl_formal_workers.R
if ($LASTEXITCODE -ne 0) { throw '3PL worker combination failed.' }
$env:AO_MODE = 'formal'
& Rscript validation\summarize_penalized_3pl_formal_200.R
if ($LASTEXITCODE -ne 0) { throw '3PL formal summary failed.' }
& Rscript validation\audit_penalized_3pl_formal_200.R
if ($LASTEXITCODE -ne 0) { throw '3PL formal audit failed.' }
Write-Output 'PENALIZED_3PL_COORDINATOR_OK'

