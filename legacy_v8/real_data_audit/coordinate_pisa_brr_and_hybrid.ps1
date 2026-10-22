$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
Set-Location -LiteralPath $root

while (Get-CimInstance Win32_Process | Where-Object {
    $_.Name -match '^R(script)?(.exe)?$' -and
    $_.CommandLine -match 'run_pisa2022_brr_80[.]R'
  }) {
  Start-Sleep -Seconds 30
}

& Rscript real_data_audit\summarize_pisa2022_brr_80.R
if ($LASTEXITCODE -ne 0) { throw 'PISA BRR summary failed.' }
& Rscript real_data_audit\audit_pisa2022_brr_80.R
if ($LASTEXITCODE -ne 0) { throw 'PISA BRR audit failed.' }
& Rscript real_data_audit\run_pisa2022_hybrid_3pl_full.R
if ($LASTEXITCODE -ne 0) { throw 'PISA hybrid full fit failed.' }
& Rscript real_data_audit\audit_pisa2022_hybrid_3pl_full.R
if ($LASTEXITCODE -ne 0) { throw 'PISA hybrid full audit failed.' }
Write-Output 'PISA_BRR_AND_HYBRID_COORDINATOR_OK'
