#!/bin/sh
# QC2 POSIX Matrix Runner
# Runs a configurable shard of Make build/test combinations.
# Strictly POSIX sh compatible (Ubuntu dash, MSYS2 bash, FreeBSD/NetBSD/OpenBSD sh).

set -u

MAKE_CMD=${MAKE_CMD:-make}
COMPILERS=${COMPILERS:-gcc}
PRECISIONS=${PRECISIONS:-"FLOAT DOUBLE LONG_DOUBLE"}
OPENMP_VALS=${OPENMP_VALS:-"0 1"}
ALIGNED_VALS=${ALIGNED_VALS:-"0 1"}
TRIG_VALS=${TRIG_VALS:-"0 1"}
DEBUG_VALS=${DEBUG_VALS:-"0 1"}
PORTABLE_VALS=${PORTABLE_VALS:-"0 1"}
LTO_VALS=${LTO_VALS:-"0 1"}
OPENCL_VALS=${OPENCL_VALS:-"0"}
OPENCL_VERSIONS=${OPENCL_VERSIONS:-"120 200"}
INCLUDE_SANITIZE=${INCLUDE_SANITIZE:-0}
U3_STEP=${U3_STEP:-45}
RUN_CPP=${RUN_CPP:-0}
FAIL_FAST=${FAIL_FAST:-0}
DRY_RUN=${DRY_RUN:-0}

is_true() {
    case "$1" in
        1|true|TRUE|yes|YES) return 0 ;;
        *) return 1 ;;
    esac
}

has_word() {
    case " $1 " in
        *" $2 "*) return 0 ;;
        *) return 1 ;;
    esac
}

TOTAL=0
PASSED=0
FAILED=0
FAILED_LIST=""
LOG_FILE=".qc2_ci_case_$$.log"

cleanup() {
    rm -f "$LOG_FILE"
}
trap cleanup EXIT INT TERM

if is_true "$RUN_CPP"; then
    TARGETS="clean test test-cpp"
else
    TARGETS="clean test"
fi

run_case() {
    case_compiler="$1"
    shift
    case_args="COMPILER=$case_compiler"
    if [ "$case_compiler" = "egcc" ]; then
        case_args="$case_args CXX=eg++"
    fi
    case_args="$case_args $*"

    TOTAL=$((TOTAL + 1))

    if is_true "$DRY_RUN"; then
        printf '[DRY_RUN #%d] %s %s %s U3_TEST_STEP_DEG=%s\n' "$TOTAL" "$MAKE_CMD" "$TARGETS" "$case_args" "$U3_STEP"
        PASSED=$((PASSED + 1))
        return 0
    fi

    start_ts=$(date +%s)
    # shellcheck disable=SC2086
    if $MAKE_CMD $TARGETS $case_args U3_TEST_STEP_DEG="$U3_STEP" > "$LOG_FILE" 2>&1; then
        end_ts=$(date +%s)
        elapsed=$((end_ts - start_ts))
        printf '[%d] PASS (%ds): %s\n' "$TOTAL" "$elapsed" "$case_args"
        PASSED=$((PASSED + 1))
    else
        end_ts=$(date +%s)
        elapsed=$((end_ts - start_ts))
        printf '[%d] FAIL (%ds): %s\n' "$TOTAL" "$elapsed" "$case_args"
        printf '--- Last 120 lines of log ---\n'
        tail -n 120 "$LOG_FILE"
        printf '--- End log ---\n'
        FAILED=$((FAILED + 1))
        FAILED_LIST="${FAILED_LIST}  - ${case_args}
"
        if is_true "$FAIL_FAST"; then
            printf 'SUMMARY: total=%d passed=%d failed=%d (stopped on fail_fast)\n' "$TOTAL" "$PASSED" "$FAILED"
            exit 1
        fi
    fi
}

for ocl in $OPENCL_VALS; do
    if [ "$ocl" = "0" ]; then
        for c in $COMPILERS; do
            for prec in $PRECISIONS; do
                for omp in $OPENMP_VALS; do
                    for aligned in $ALIGNED_VALS; do
                        for trig in $TRIG_VALS; do
                            if has_word "$DEBUG_VALS" "1"; then
                                run_case "$c" "PRECISION=$prec" "OPENMP=$omp" "ALIGNED_MEMORY=$aligned" "USE_TRIG_TABLES=$trig" "OPENCL=0" "DEBUG=1"
                            fi
                            if has_word "$DEBUG_VALS" "0"; then
                                for portable in $PORTABLE_VALS; do
                                    for lto in $LTO_VALS; do
                                        run_case "$c" "PRECISION=$prec" "OPENMP=$omp" "ALIGNED_MEMORY=$aligned" "USE_TRIG_TABLES=$trig" "OPENCL=0" "DEBUG=0" "PORTABLE=$portable" "LTO=$lto"
                                    done
                                done
                            fi
                        done
                    done
                done
            done
        done

        if is_true "$INCLUDE_SANITIZE"; then
            for c in $COMPILERS; do
                for prec in $PRECISIONS; do
                    for omp in $OPENMP_VALS; do
                        for aligned in $ALIGNED_VALS; do
                            for trig in $TRIG_VALS; do
                                run_case "$c" "PRECISION=$prec" "OPENMP=$omp" "ALIGNED_MEMORY=$aligned" "USE_TRIG_TABLES=$trig" "OPENCL=0" "DEBUG=1" "SANITIZE=1"
                            done
                        done
                    done
                done
            done

            for c in $COMPILERS; do
                for prec in $PRECISIONS; do
                    for aligned in $ALIGNED_VALS; do
                        for trig in $TRIG_VALS; do
                            run_case "$c" "PRECISION=$prec" "OPENMP=0" "ALIGNED_MEMORY=$aligned" "USE_TRIG_TABLES=$trig" "OPENCL=0" "DEBUG=1" "TSAN=1"
                        done
                    done
                done
            done
        fi
    elif [ "$ocl" = "1" ]; then
        for c in $COMPILERS; do
            for prec in $PRECISIONS; do
                if [ "$prec" = "LONG_DOUBLE" ]; then
                    continue
                fi
                for omp in $OPENMP_VALS; do
                    for aligned in $ALIGNED_VALS; do
                        for trig in $TRIG_VALS; do
                            for clver in $OPENCL_VERSIONS; do
                                if has_word "$DEBUG_VALS" "1"; then
                                    run_case "$c" "PRECISION=$prec" "OPENMP=$omp" "ALIGNED_MEMORY=$aligned" "USE_TRIG_TABLES=$trig" "OPENCL=1" "OPENCL_VERSION=$clver" "DEBUG=1"
                                fi
                                if has_word "$DEBUG_VALS" "0"; then
                                    for portable in $PORTABLE_VALS; do
                                        for lto in $LTO_VALS; do
                                            run_case "$c" "PRECISION=$prec" "OPENMP=$omp" "ALIGNED_MEMORY=$aligned" "USE_TRIG_TABLES=$trig" "OPENCL=1" "OPENCL_VERSION=$clver" "DEBUG=0" "PORTABLE=$portable" "LTO=$lto"
                                        done
                                    done
                                fi
                            done
                        done
                    done
                done
            done
        done
    else
        printf 'Invalid OPENCL value: %s\n' "$ocl" >&2
        exit 2
    fi
done

printf 'SUMMARY: total=%d passed=%d failed=%d\n' "$TOTAL" "$PASSED" "$FAILED"
if [ "$FAILED" -ne 0 ]; then
    printf 'Failed configurations:\n%s' "$FAILED_LIST"
    exit 1
fi
exit 0
