#!/bin/sh
# Run the pipeline (discovery/discover.jl: the structural constructions of Section 2.1, then the projection search of
# Section 2.2) on every smooth reflexive polytope of whole dimensions, streamed from polyDB.
#
#   sh discovery/discover_dimensions.sh OUT [JOBS [DIM ...]]
#
#   OUT    the run directory.  For each dimension d:
#            OUT/dim<d>/journal-*.jsonl                 one line per polytope: decision, method, seconds, statistics
#            OUT/dim<d>/certificates-*/ID.proof.json.gz the certificate (with ID.proof.json.hpps.json.gz for a projection)
#            OUT/dim<d>/log-*.txt                       what Julia printed
#   JOBS   Julia processes per dimension (default 1).  With JOBS > 1, a dimension with more than 500 polytopes is split
#          into JOBS shards that run side by side (discover.jl --shard k/JOBS).
#   DIM    the dimensions (default: 1 2 3 4 5 6 7)
#   CAPS   (environment) the caps of the projection search: main3 (default; last polytopes of dimension <= 3), main4
#          (dimension <= 4) or escalation; see docs/DISCOVERY.md.  A second run with other caps works on the polytopes
#          the first one left open.
#   ARCHIVE8  (environment) Paffenholz's file smooth_fano_8d.gz.  When it is set, dimension 8 is read from this file
#          and not from polyDB (discover.jl --archive; Julia checks its SHA-256).  The shards are then ranges of the
#          file, a polytope that is in a journal is not tried again with other caps, and JOBS must stay the same
#          between starts.
#   TASK   (environment) K: run only shard K of JOBS, in this process, and stop.  This is one task of an array job on a
#          cluster, for dimensions 8 and 9 (docs/DISCOVERY.md, section 7):
#              TASK=$K sh discovery/discover_dimensions.sh OUT 192 9
#          A task does not install packages (run the Pkg.instantiate line once before the job), JOBS must be the same
#          for all tasks and all starts, and the exit status is 0 only when the shard is finished.
#
# Needs Julia >= 1.11 with OSCAR (julia --project=. -e 'using Pkg; Pkg.instantiate()') and a connection to polyDB.
#
# The run can be stopped (Ctrl-C) and started again with the same command: every process continues from its own
# journal, and a polytope whose journal line says proved_yes is skipped.  JOBS may be changed between starts: the
# journals of the new shards are first filled with what the old ones proved (discovery/reshard_journals.py).  A
# process that stops with an error is started again by this script: polyDB drops a connection that has been idle
# while a batch of polytopes was being worked on, about once per thousand polytopes.  It gives up on a process only
# after three starts in a row that add nothing to the journal.  On macOS the processes run under `caffeinate -i`, so
# the machine does not go to sleep.
#
# Shards need the list of identifiers of the dimension, OUT/ids/dim<d>/ids.txt.gz; when it is not there it is written
# from certificates/dim<d>/INDEX.tsv.gz (or write it from Paffenholz's files: discovery/paffenholz.py ids).
#
# Afterwards:  python3 discovery/collect.py --run OUT --dims DIM ...   (certificates/dim<d>/ from the run)

set -u
TARGET=${1:?"usage: discover_dimensions.sh OUT [JOBS [DIM ...]]"}
JOBS=${2:-1}
[ $# -ge 2 ] && shift 2 || shift
DIMS=${*:-"1 2 3 4 5 6 7"}
CAPS=${CAPS:-main3}
if [ "${TASK+set}" = set ] && [ -z "$TASK" ]; then
  echo "TASK is set but empty: give the number of the task, as in TASK=7" >&2
  exit 2
fi
TASK=${TASK:-}
if [ -n "$TASK" ]; then
  case "$TASK" in *[!0-9]*) echo "TASK must be a number from 1 to JOBS" >&2; exit 2 ;; esac
  case "$JOBS" in *[!0-9]*) echo "JOBS must be a number" >&2; exit 2 ;; esac
  if [ "$TASK" -lt 1 ] || [ "$TASK" -gt "$JOBS" ]; then echo "TASK=$TASK is not one of the shards 1 to $JOBS" >&2; exit 2; fi
fi
REPO=$(cd "$(dirname "$0")/.." && pwd)
JULIA=${JULIA:-julia}
if ! mkdir -p "$TARGET" 2>/dev/null || ! OUT=$(cd "$TARGET" 2>/dev/null && pwd) || [ -z "$OUT" ]; then
  echo "cannot create or enter the run directory $TARGET (is its drive connected?)" >&2
  exit 2
fi
KEEP_AWAKE=""
command -v caffeinate >/dev/null 2>&1 && KEEP_AWAKE="caffeinate -i"

if [ -z "$TASK" ]; then
  "$JULIA" --project="$REPO" -e 'using Pkg; Pkg.instantiate()' || { echo "Pkg.instantiate failed" >&2; exit 2; }
fi
export QT_SKIP_INSTANTIATE=1
export QT_DATA="$OUT/ids"            # discover.jl --shard reads $QT_DATA/dim<d>/ids.txt.gz

lines() {
  if [ -f "$1" ]; then echo $(( $(wc -l < "$1") )); else echo 0; fi
}

# Ctrl-C (or a closed terminal) stops everything: the shards run in the background, where the shell would otherwise
# shield them from the interrupt and start them again.  `kill 0` ends every process of this script's process group.
trap 'trap - INT TERM HUP; echo "interrupted: stopping the Julia processes" >&2; kill 0 2>/dev/null; exit 130' INT TERM HUP

# One Julia process, started again whenever it stops with an error, as long as its journal keeps growing.
#   run_julia LOG JOURNAL <arguments of discover.jl>
run_julia() {
  log=$1
  journal=$2
  shift 2
  attempt=0
  idle=0
  while :; do
    attempt=$((attempt + 1))
    before=$(lines "$journal")
    echo "--- attempt $attempt: $(date)" >> "$log" || return 1
    if [ -n "$ARCHIVE" ]; then
      $KEEP_AWAKE "$JULIA" --project="$REPO" "$REPO/discovery/discover.jl" "$@" --archive "$ARCHIVE" >> "$log" 2>&1
    else
      $KEEP_AWAKE "$JULIA" --project="$REPO" "$REPO/discovery/discover.jl" "$@" >> "$log" 2>&1
    fi
    status=$?
    [ "$status" -eq 0 ] && return 0
    if [ "$status" -ge 128 ]; then           # ended by a signal (interrupt, kill): not started again
      echo "--- stopped by signal $((status - 128))" >> "$log"
      return "$status"
    fi
    if [ "$(lines "$journal")" -gt "$before" ]; then idle=0; else idle=$((idle + 1)); fi
    if [ "$idle" -ge 3 ]; then
      echo "--- given up: three starts in a row added nothing to the journal" >> "$log"
      return 1
    fi
    sleep 10
  done
}

UNFINISHED=0
for d in $DIMS; do
  RUN="$OUT/dim$d"
  mkdir -p "$RUN" || { echo "cannot write to $OUT (is its drive still connected?)" >&2; exit 2; }
  ARCHIVE=""
  if [ "$d" = 8 ] && [ -n "${ARCHIVE8:-}" ]; then
    [ -f "$ARCHIVE8" ] || { echo "ARCHIVE8=$ARCHIVE8 is not a file" >&2; exit 2; }
    ARCHIVE=$(cd "$(dirname "$ARCHIVE8")" && pwd)/$(basename "$ARCHIVE8")
  fi
  IDS="$OUT/ids/dim$d/ids.txt.gz"
  if [ ! -f "$IDS" ] && [ -f "$REPO/certificates/dim$d/INDEX.tsv.gz" ]; then
    mkdir -p "$OUT/ids/dim$d"
    # written under another name and then renamed, so that tasks that start together never read half a list
    gzip -dc "$REPO/certificates/dim$d/INDEX.tsv.gz" | tail -n +2 | cut -f1 | sort | gzip > "$IDS.$$.tmp" &&
      mv "$IDS.$$.tmp" "$IDS"
  fi
  COUNT=0
  [ -f "$IDS" ] && COUNT=$(gzip -dc "$IDS" | grep -c .)
  START=$(date +%s)
  if [ -n "$TASK" ]; then
    if [ -z "$ARCHIVE" ] && [ "$COUNT" -eq 0 ]; then
      echo "no list of identifiers $IDS (and no certificates/dim$d/INDEX.tsv.gz to write it from)" >&2
      exit 2
    fi
    echo "=== dimension $d: shard $TASK of $JOBS, caps $CAPS${ARCHIVE:+, from $ARCHIVE} -> $RUN"
    if [ -z "$ARCHIVE" ] && [ "$COUNT" -gt $((JOBS * 500000)) ]; then
      echo "    warning: more than 500,000 polytopes per shard; polyDB may refuse the query (docs/DISCOVERY.md, section 7)"
    fi
    JOURNAL="$RUN/journal-shard-$(printf '%04d' "$TASK")-of-$JOBS.jsonl"
    FINISHED=0
    run_julia "$RUN/log-shard-$TASK.txt" "$JOURNAL" --dimension "$d" --output "$RUN" --caps "$CAPS" --shard "$TASK/$JOBS" &&
      FINISHED=1
    END=$(date +%s)
    PROVED=0
    [ -f "$JOURNAL" ] && PROVED=$(grep -c '"decision":"proved_yes"' "$JOURNAL")
    echo "=== dimension $d, shard $TASK of $JOBS: $(lines "$JOURNAL") lines in the journal, $PROVED proved_yes, $((END - START)) s"
    if [ "$FINISHED" -eq 0 ]; then
      echo "    not finished; see the end of $RUN/log-shard-$TASK.txt, and start the same command again to continue"
      UNFINISHED=1
    fi
    continue
  fi
  if [ "$JOBS" -gt 1 ] && [ "$COUNT" -gt 500 ]; then
    echo "=== dimension $d: $COUNT polytopes in $JOBS shards, caps $CAPS${ARCHIVE:+, from $ARCHIVE} -> $RUN"
    if [ -z "$ARCHIVE" ] && [ "$COUNT" -gt $((JOBS * 500000)) ]; then
      echo "    warning: more than 500,000 polytopes per shard; a shard sends its identifiers to polyDB in one query of"
      echo "    at most 16 MB, so it may be refused: use more processes (docs/DISCOVERY.md, section 7)"
    fi
    # what an earlier run with another number of processes proved goes to the journals of these shards
    if [ -z "$ARCHIVE" ] && ls "$RUN"/journal-*.jsonl >/dev/null 2>&1; then
      python3 "$REPO/discovery/reshard_journals.py" "$RUN" "$JOBS" --ids "$IDS" > "$RUN/log-reshard.txt" 2>&1 ||
        echo "    discovery/reshard_journals.py failed (see $RUN/log-reshard.txt): polytopes proved with another number of processes are proved again"
    fi
    PIDS=""
    for k in $(seq 1 "$JOBS"); do
      run_julia "$RUN/log-shard-$k.txt" "$RUN/journal-shard-$(printf '%04d' "$k")-of-$JOBS.jsonl" \
        --dimension "$d" --output "$RUN" --caps "$CAPS" --shard "$k/$JOBS" &
      PIDS="$PIDS $!"
    done
    PROCESSES=$JOBS
    FINISHED=0
    for pid in $PIDS; do
      wait "$pid" && FINISHED=$((FINISHED + 1))
    done
  else
    echo "=== dimension $d, caps $CAPS${ARCHIVE:+, from $ARCHIVE} -> $RUN"
    PROCESSES=1
    FINISHED=0
    run_julia "$RUN/log-all.txt" "$RUN/journal-all.jsonl" --dimension "$d" --output "$RUN" --caps "$CAPS" && FINISHED=1
  fi
  END=$(date +%s)
  IDS_DONE=$(cat "$RUN"/journal-*.jsonl 2>/dev/null | grep -o '"id":"[^"]*"' | sort -u | grep -c .)
  PROVED=$(cat "$RUN"/journal-*.jsonl 2>/dev/null | grep '"decision":"proved_yes"' | grep -o '"id":"[^"]*"' | sort -u | grep -c .)
  echo "=== dimension $d: $IDS_DONE polytopes in the journal, $PROVED proved_yes, $FINISHED of $PROCESSES process(es) finished, $((END - START)) s"
  if [ "$FINISHED" -lt "$PROCESSES" ]; then
    echo "    not finished; see the end of $RUN/log-*.txt, and start the same command again to continue"
    UNFINISHED=1
  fi
done
exit "$UNFINISHED"
