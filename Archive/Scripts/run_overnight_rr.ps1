# run_overnight_rr.ps1
# Unattended overnight orchestration for raw_rich (_rr) pipelines.
# 15_SEMs_all_rr.R is assumed already running; waits for DONE, then:
#   bees+sdlngs rerun -> pasture -> cacao
# Uses relative script paths to avoid spaces-in-path argument issues.

$project  = "C:\Users\arebe\Senckenberg Dropbox\Anna Rebello Landim\GitHub\HH_synthesis"
$rscript  = "C:\Program Files\R\R-4.5.3\bin\Rscript.exe"
$outdir   = "$project\Output"
$master   = "$outdir\overnight_rr_master.log"

Set-Location $project

function TS { Get-Date -Format "yyyy-MM-dd HH:mm:ss" }

function Log-Msg {
    param([string]$msg)
    $line = "[$(TS)] $msg"
    Write-Host $line
    try { Add-Content -Path $master -Value $line -ErrorAction SilentlyContinue } catch {}
}

# Run an R script using a relative path (avoids spaces in argv).
# Logs stdout -> $logFile, stderr -> $errFile. Returns exit code.
function Run-R {
    param([string]$relScript, [string]$logFile, [string]$errFile)
    $leaf = Split-Path $relScript -Leaf
    Log-Msg "START: $leaf"
    $proc = Start-Process `
        -FilePath   $rscript `
        -ArgumentList @("--no-save", "--no-restore", $relScript) `
        -WorkingDirectory $project `
        -RedirectStandardOutput $logFile `
        -RedirectStandardError  $errFile `
        -Wait -PassThru
    $code = $proc.ExitCode
    Log-Msg "END:   $leaf  (exit=$code)"
    return $code
}

# ------------------------------------------------------------------ #
Log-Msg "=== Overnight RR orchestration started ($(TS)) ==="
Log-Msg "project : $project"
Log-Msg "rscript : $rscript"

# ------------------------------------------------------------------ #
# Step 1: Wait for 15_SEMs_all_rr.R (data_all rr) to complete        #
# ------------------------------------------------------------------ #
$log15 = "$outdir\15_all_rr.log"
Log-Msg "Polling for 15_SEMs_all_rr.R DONE..."
$waited = 0
while ($true) {
    $content = Get-Content $log15 -Raw -ErrorAction SilentlyContinue
    if ($content -and $content -match "15_SEMs_all_rr\.R DONE") {
        Log-Msg "data_all rr complete."
        break
    }
    Start-Sleep -Seconds 120
    $waited += 120
    if ($waited % 600 -eq 0) { Log-Msg "  ...still waiting ($waited s)" }
}

# ------------------------------------------------------------------ #
# Step 2: bees + sdlngs rerun if either is missing Stage 2 files      #
# ------------------------------------------------------------------ #
$bees_s2   = (Get-ChildItem "$project\Output\Models" -Filter "bees_a_rr_*_5.rds"   -EA SilentlyContinue).Count
$sdlngs_s2 = (Get-ChildItem "$project\Output\Models" -Filter "sdlngs_a_rr_*_5.rds" -EA SilentlyContinue).Count
Log-Msg "bees Stage2 files: $bees_s2  |  sdlngs Stage2 files: $sdlngs_s2"

if ($bees_s2 -eq 0 -or $sdlngs_s2 -eq 0) {
    Log-Msg "Running bees+sdlngs rerun..."
    $c = Run-R "Scripts\15bc_bees_sdlngs_all_rr.R" "$outdir\15bc_reruns_rr.log" "$outdir\15bc_reruns_rr.err"
    if ($c -ne 0) { Log-Msg "WARNING: bees+sdlngs rerun exit=$c -- continuing." }
} else {
    Log-Msg "bees and sdlngs Stage 2 present -- skipping rerun."
}

# ------------------------------------------------------------------ #
# Step 3: Pasture raw_rich                                             #
# ------------------------------------------------------------------ #
$c = Run-R "Scripts\16_SEMs_pasture_rr.R" "$outdir\16_pasture_rr.log" "$outdir\16_pasture_rr.err"
if ($c -ne 0) { Log-Msg "WARNING: pasture rr exit=$c -- continuing." }

# ------------------------------------------------------------------ #
# Step 4: Cacao raw_rich (noc_insc excluded)                          #
# ------------------------------------------------------------------ #
$c = Run-R "Scripts\17_SEMs_cacao_rr.R" "$outdir\17_cacao_rr.log" "$outdir\17_cacao_rr.err"
if ($c -ne 0) { Log-Msg "WARNING: cacao rr exit=$c" }

# ------------------------------------------------------------------ #
Log-Msg "=== ALL OVERNIGHT TASKS COMPLETE ==="
Log-Msg "Log files:"
Log-Msg "  data_all rr  : $outdir\15_all_rr.log"
Log-Msg "  reruns       : $outdir\15bc_reruns_rr.log"
Log-Msg "  pasture rr   : $outdir\16_pasture_rr.log"
Log-Msg "  cacao rr     : $outdir\17_cacao_rr.log"
Log-Msg "  master       : $master"
