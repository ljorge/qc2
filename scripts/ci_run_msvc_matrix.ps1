# QC2 Windows MSVC Matrix Runner
# Runs all 24 CMake/Ninja feature combinations for a given BuildType (Debug or Release).

[CmdletBinding()]
param(
    [ValidateSet('Debug', 'Release')]
    [string]$BuildType = 'Release',
    [string]$U3Step = '45',
    [switch]$FailFast,
    [switch]$DryRun
)

$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $false

$precisions = @('FLOAT', 'DOUBLE', 'LONG_DOUBLE')
$openmpVals = @('OFF', 'ON')
$alignedVals = @('OFF', 'ON')
$trigVals = @('OFF', 'ON')

$total = 0
$passed = 0
$failed = 0
$failedList = @()

foreach ($prec in $precisions) {
    foreach ($omp in $openmpVals) {
        foreach ($aligned in $alignedVals) {
            foreach ($trig in $trigVals) {
                $total++
                $spec = "BuildType=$BuildType PRECISION=$prec OPENMP=$omp ALIGNED=$aligned TRIG=$trig U3_STEP=$U3Step"

                if ($DryRun) {
                    Write-Host "[DRY_RUN #$total] $spec"
                    $passed++
                    continue
                }

                $sw = [System.Diagnostics.Stopwatch]::StartNew()
                try {
                    if (Test-Path -LiteralPath 'bld') {
                        Remove-Item -LiteralPath 'bld' -Recurse -Force
                    }

                    & cmake -S . -B bld -G Ninja `
                        "-DCMAKE_BUILD_TYPE=$BuildType" `
                        "-DQC2_PRECISION=$prec" `
                        "-DQC2_OPENMP=$omp" `
                        "-DQC2_ALIGNED_MEMORY=$aligned" `
                        "-DQC2_USE_TRIG_TABLES=$trig" `
                        "-DQC2_U3_TEST_STEP_DEG=$U3Step"
                    if ($LASTEXITCODE -ne 0) { throw "cmake configure failed (exit $LASTEXITCODE)" }

                    & cmake --build bld
                    if ($LASTEXITCODE -ne 0) { throw "cmake build failed (exit $LASTEXITCODE)" }

                    & ctest --test-dir bld --output-on-failure
                    if ($LASTEXITCODE -ne 0) { throw "ctest failed (exit $LASTEXITCODE)" }

                    $sw.Stop()
                    Write-Host "[$total] PASS ($([int]$sw.Elapsed.TotalSeconds)s): $spec"
                    $passed++
                }
                catch {
                    $sw.Stop()
                    Write-Host "[$total] FAIL ($([int]$sw.Elapsed.TotalSeconds)s): $spec :: $_"
                    $failed++
                    $failedList += $spec
                    if ($FailFast) {
                        Write-Host "SUMMARY: total=$total passed=$passed failed=$failed (stopped on FailFast)"
                        exit 1
                    }
                }
            }
        }
    }
}

Write-Host "SUMMARY: total=$total passed=$passed failed=$failed"
if ($failed -ne 0) {
    Write-Host "Failed configurations:"
    foreach ($item in $failedList) {
        Write-Host "  - $item"
    }
    exit 1
}
exit 0
