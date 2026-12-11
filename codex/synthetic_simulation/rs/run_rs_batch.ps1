param([Parameter(Mandatory=$true)][string]$Repo,[Parameter(Mandatory=$true)][string]$DataDir,
      [Parameter(Mandatory=$true)][string]$Rscript,[int]$Workers=6,[string]$Manifest="")
$rootDir=$PSScriptRoot
if (-not $Manifest) { $Manifest=Join-Path $rootDir "run_manifest.csv" }
$rows=Import-Csv -LiteralPath $Manifest
$results=$rows | ForEach-Object -ThrottleLimit $Workers -Parallel {
   $d=$using:rootDir; $id=$_.condition; $v=$_.variant
   $env:OMP_NUM_THREADS="1"; $env:OPENBLAS_NUM_THREADS="1"; $env:MKL_NUM_THREADS="1"
   $fname=Join-Path "$d/fits" ("rs_{0}_{1}.rds" -f $id,$v)
   if (Test-Path -LiteralPath $fname) { [pscustomobject]@{condition=$id;variant=$v;exit=0};return }
   $log=Join-Path "$d/logs" ("{0}_{1}.log" -f $id,$v)
   & $using:Rscript --vanilla "$d/run_rs.R" $using:Repo $using:DataDir "$d/fits" $id $v *> $log
   $status=$LASTEXITCODE
   [pscustomobject]@{condition=$id;variant=$v;exit=$status}
}
$results | Export-Csv -LiteralPath (Join-Path $rootDir ("status_"+[io.path]::GetFileNameWithoutExtension($Manifest)+".csv"))
$failed=@($results | Where-Object { $_.exit -ne 0 })
if ($failed.Count) { $failed | Format-Table; exit 1 }
