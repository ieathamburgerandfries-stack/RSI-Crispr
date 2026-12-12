#!/usr/bin/env bash
# Build the project folder from a bare clone, then run Part 1 of README.md: no data to a working `data/interim/`.
#
# A clone of this repository holds no data. `data/` and `external_data/` sit beside it, outside both repositories and
# ignored by git (9.8 GB on the laptop this was developed on), so a fresh machine -- a cloud container above all -- has
# the code and none of the inputs. This script puts them there. Everything it fetches is public and pinned to a commit,
# and every file is verified by SHA-256 against the one the stored results were made with, so a successful run leaves a
# project folder that rebuilds the shipped models byte for byte (README.md Part 1.6). The one input it cannot fetch is
# Noshay et al. 2023's published matrix, which is a journal supplement behind no stable URL: give it with --matrix, as
# a local path or as a URL of your own that the machine can reach.
#
# Without --matrix it still works, for the curated cohort. Steps 1.2 and 1.3 exist to learn two lookup tables from that
# matrix -- `qct_lookup_tables.json` and `v_column_mapping.json` -- and those two ship in `sgrna/build/` (624 KB), so
# with no matrix the script copies them into `data/interim/` and runs 1.4 to 1.7 only. What you lose is the published
# 13,880-guide frame: `guide_index.csv`, `base_X.npy`, `qct_columns.csv`, the `in_published` flag of
# `expanded_meta.json`, and anything that reads them (the head-to-head, Part 2.1's anchor). The curated 33,567-guide
# cohort, the shipped models and the design tool are all built either way.
#
#   ./run_bootstrap.sh --check                                  # one line per input: present and verified, present and different, or missing
#   ./run_bootstrap.sh --matrix https://example.org/ecoli_feature_matrix.csv
#   ./run_bootstrap.sh --matrix /mnt/share/ecoli_feature_matrix.csv --inputs-only
#   PY=/usr/bin/python3 ./run_bootstrap.sh --matrix ...          # that interpreter, instead of making <project>/.venv
#
# Flags:
#   --matrix SRC    Noshay et al.'s `ecoli_feature_matrix.csv`: a local path (copied) or an http/https URL (fetched with
#                   curl). Not needed once `data/raw/ecoli_feature_matrix.csv` is in place with the right hash, and not
#                   needed at all for the curated cohort (see above).
#   --check         print the state of every input and exit 0; writes nothing, fetches nothing, and does not need --matrix.
#   --inputs-only   fetch and verify the inputs, then stop before the build steps.
#   --steps LIST    which build steps to run, space- or comma-separated. In the order they must run:
#                     index decode curated features models check   (the default: README.md Part 1.2 to 1.7)
#                     cache                                        (also `build_matrix --cache`, the published-frame .npy of Part 2.1)
#   --full          install the eight further packages of Part 0 as well as the five the build needs (adds torch, ~2 GB).
#   --crisprhal-full  clone the whole crisprHAL repository (144 MB) instead of fetching the two curated files the build
#                   reads. Needed only for Part 3, which runs their published weights.
#   --force         replace an input that is there and whose hash does not match. Without it the script stops: a
#                   mismatch is a different file, not a partial download, since every fetch lands on `.part` first.
#   --help          this header's usage block.
#
# Env:
#   PY=<interpreter>   use this interpreter and do not make `<project>/.venv`; the same variable `run_ext.sh` takes.
#
# The pinned package versions are not written here: they are read out of the `pip install` lines of `../README.md`
# (the five) and `README.md` (the eight of --full), so there is one place they can be wrong.
#
# Why one source is cloned and the other is not: GitHub serves a single file at a pinned commit, so crisprHAL's two
# curated files come down as 13 MB rather than the repository's 144 MB; gitlab.pasteur.fr answers 403 to the same kind of
# request, so CRISPRBact is cloned (26 MB).
#
# Reads:  `../README.md` and `README.md` (the pip lines); `sgrna/features/dinucleotide_shape_scales.tsv`,
#         `sgrna/build/qct_lookup_tables.json` and `sgrna/build/v_column_mapping.json` (all copied out).
# Writes: `<project>/data/raw/`, `<project>/data/reference/`, `<project>/external_data/{crisprHAL,CRISPRBact}/`,
#         `<project>/.venv/` (unless PY is set), and, through `run_ext.sh`, every file Part 1 writes:
#         `<project>/data/interim/` (about 1.1 GB), `models/facer{,_default}.{ubj,json}`, `results/design_check.csv`.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"    # .../RSI-Crispr/Runjia
FORK="$(dirname "$HERE")"
PROJECT="$(dirname "$FORK")"

STEP_NAMES="index decode curated features models check cache"
MATRIX=""; CHECK=0; INPUTS_ONLY=0; FULL=0; FORCE=0; HAL_FULL=0
STEPS="index decode curated features models check"
while [ $# -gt 0 ]; do
  case "$1" in
    --matrix)      MATRIX="${2:?--matrix needs a path or URL}"; shift 2 ;;
    --check)       CHECK=1; shift ;;
    --inputs-only) INPUTS_ONLY=1; shift ;;
    --steps)       STEPS="$(echo "${2:?--steps needs a list}" | tr ',' ' ')"; shift 2 ;;
    --full)        FULL=1; shift ;;
    --crisprhal-full) HAL_FULL=1; shift ;;
    --force)       FORCE=1; shift ;;
    --help|-h)     sed -n '2,/^set -euo/p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//; $d'; exit 0 ;;
    *) echo "run_bootstrap.sh: unknown flag $1 (--help lists them)" >&2; exit 2 ;;
  esac
done

for step in $STEPS; do        # before anything runs, so a typo costs nothing
  case " $STEP_NAMES " in *" $step "*) ;; *) echo "run_bootstrap.sh: unknown step '$step' (one of: $STEP_NAMES)" >&2; exit 2 ;; esac
done

say()  { printf '%s\n' "$*"; }
die()  { printf 'run_bootstrap.sh: %s\n' "$*" >&2; exit 1; }
need() { command -v "$1" >/dev/null 2>&1 || die "$1 is not installed"; }

# sha256 of a file, on macOS and Linux alike.
sha256() {
  if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1
  elif command -v shasum  >/dev/null 2>&1; then shasum -a 256 "$1" | cut -d' ' -f1
  else die "no sha256sum or shasum to verify the inputs with"; fi
}

# The inputs, as `path under <project>|sha256|where it comes from`. Each hash is of the file the stored results were
# made with, taken from this laptop's own project folder; a mismatch means a different file, not a slower download.
INPUTS="
data/raw/ecoli_feature_matrix.csv|397b31199d403935a9e38bc59b8f84d742761ad5e7ec3c219f51479611c70abe|--matrix (Noshay et al. 2023, NAR 51:10147, supplementary matrix, 198 MB)
data/reference/NC_000913.2.fasta|06b8e3cc69b7bfeacd42ad18072c7ecb55eb6dffbedcca2bc4853c4b68a4b047|CRISPRBact clone, badSeed_public/ecoli-COLI-K12.fsa
data/reference/genes_NC_000913.2.tsv|896700b2f6974cd16857946f81bf9f8cdb072422679fca135405a6897c5fc218|CRISPRBact clone, badSeed_public/genes.txt
data/reference/dinucleotide_shape_scales.tsv|46c286f1b0048e30e66cf169e2dba1c9e072c59462f87cf27b37b6ee5c02a70e|this repository, sgrna/features/
external_data/crisprHAL/data/WT-SpCas9_training_data.csv|4ec0bf3eb37cb9b5863c11e307e628ab8d0819a21f90f248e9f3f1a352254e11|github.com/tbrowne5/crisprHAL, pinned
external_data/crisprHAL/data/WT-SpCas9_testing_data.csv|127d5b7c3f5c9df84351a9bf6b12ad7b13570a2d510170855bda6bfb4f233e42|github.com/tbrowne5/crisprHAL, pinned
external_data/precise1k/data/annotation/gene_info.csv|355de1157a4837180cb0c3d625a7a4f26903ba0d50f2bf3ca769949e90dbcb90|github.com/SBRG/precise1k, pinned (the b-number of each gene)
"

# The three public sources, each pinned to the commit this project read it at.
CRISPRHAL_URL="https://github.com/tbrowne5/crisprHAL.git"
CRISPRHAL_PIN="db753439869e96be5e41eb4c26be9f24ca5e419f"       # "Update README.md", 4 May 2026
CRISPRHAL_RAW="https://raw.githubusercontent.com/tbrowne5/crisprHAL"      # /<pin>/<path in the repository>
PRECISE1K_RAW="https://raw.githubusercontent.com/SBRG/precise1k"
PRECISE1K_PIN="4829b83ace51ee7980de6950077f1cf8f3746f88"       # the commit this project's copy is at, 29 August 2023
BADSEED_URL="https://gitlab.pasteur.fr/dbikard/badSeed_public"
BADSEED_PIN="da655dd38fe444c918ac754206568ad39e03be45"         # "updates", 13 May 2018

# state of one input: ok | different | missing
state_of() {
  local path="$1" want="$2"
  [ -f "$PROJECT/$path" ] || { echo missing; return; }
  if [ "$(sha256 "$PROJECT/$path")" = "$want" ]; then echo ok; else echo different; fi
}

report() {
  local line path want from st n_ok=0 n_bad=0 n_missing=0
  say "project folder: $PROJECT"
  say ""
  printf '%-10s %s\n' "state" "input"
  while IFS= read -r line; do
    [ -n "$line" ] || continue
    path="${line%%|*}"; want="$(echo "$line" | cut -d'|' -f2)"; from="${line##*|}"
    st="$(state_of "$path" "$want")"
    case "$st" in
      ok)        n_ok=$((n_ok+1)) ;;
      different) n_bad=$((n_bad+1)) ;;
      missing)   n_missing=$((n_missing+1)) ;;
    esac
    printf '%-10s %s\n' "$st" "$path"
    [ "$st" = ok ] || printf '%-10s   from %s\n' "" "$from"
  done <<EOF
$INPUTS
EOF
  say ""
  say "$n_ok verified, $n_bad a different file, $n_missing missing"
  [ -d "$PROJECT/data/interim" ] && say "data/interim/ exists ($(ls -1 "$PROJECT/data/interim" | wc -l | tr -d ' ') entries)" || say "data/interim/ does not exist yet"
  [ $n_bad -eq 0 ] || say "a 'different file' is not a partial download: it is not the file the stored results were made with. --force replaces it."
}

if [ "$CHECK" = 1 ]; then report; exit 0; fi

need git; need curl
say "project folder: $PROJECT"

# ---------------------------------------------------------------- 1. the inputs

# Clone a public repository at its pinned commit, if its files are not already in place (CRISPRBact, whose host does
# not serve single files, and crisprHAL under --crisprhal-full).
clone_pinned() {
  local dest="$1" url="$2" pin="$3"
  if [ -d "$PROJECT/$dest/.git" ]; then
    say "  $dest already cloned"
  else
    say "  cloning $url"
    mkdir -p "$(dirname "$PROJECT/$dest")"
    git clone --quiet "$url" "$PROJECT/$dest"
  fi
  if [ "$(git -C "$PROJECT/$dest" rev-parse HEAD)" != "$pin" ]; then
    say "  checking out $pin"
    git -C "$PROJECT/$dest" checkout --quiet "$pin" 2>/dev/null \
      || say "  WARNING: $dest is not at $pin and that commit could not be checked out; the hash checks below decide whether its files are the right ones"
  fi
}

fetch_raw() {   # fetch_raw <dest-under-project> <url>
  local dest="$1" url="$2"
  say "  fetching $dest"
  mkdir -p "$(dirname "$PROJECT/$dest")"
  curl -fL --no-progress-meter --retry 3 --retry-delay 2 --max-time 1800 -o "$PROJECT/$dest.part" "$url"
  mv "$PROJECT/$dest.part" "$PROJECT/$dest"
}

place() {   # place <dest-under-project> <source-file>
  local dest="$1" src="$2"
  mkdir -p "$(dirname "$PROJECT/$dest")"
  [ -f "$src" ] || die "expected $src after the fetch step, and it is not there"
  cp "$src" "$PROJECT/$dest"
}

want_of() { echo "$INPUTS" | grep "^$1|" | cut -d'|' -f2; }
missing() { [ "$(state_of "$1" "$(want_of "$1")")" = ok ] && return 1 || return 0; }

# An input that exists and does not match is a different file, not a partial download (every fetch below lands on
# `.part` and is moved into place), so replacing it silently would throw away whatever it is. Stop unless --force.
DIFFERENT=""
while IFS= read -r line; do
  [ -n "$line" ] || continue
  path="${line%%|*}"; want="$(echo "$line" | cut -d'|' -f2)"
  [ "$(state_of "$path" "$want")" = different ] || continue
  DIFFERENT="$DIFFERENT
  $path"
done <<EOF
$INPUTS
EOF
if [ -n "$DIFFERENT" ] && [ "$FORCE" = 0 ]; then
  die "these are there and are not the files the stored results were made with:$DIFFERENT
            --force replaces them; ./run_bootstrap.sh --check prints the state of all seven"
fi

say "inputs:"

# 1.1 the genome and the gene table (cloned), and crisprHAL's two curated files (fetched)
if missing data/reference/NC_000913.2.fasta || missing data/reference/genes_NC_000913.2.tsv; then
  clone_pinned external_data/CRISPRBact/badSeed_public "$BADSEED_URL" "$BADSEED_PIN"
  place data/reference/NC_000913.2.fasta     "$PROJECT/external_data/CRISPRBact/badSeed_public/ecoli-COLI-K12.fsa"
  place data/reference/genes_NC_000913.2.tsv "$PROJECT/external_data/CRISPRBact/badSeed_public/genes.txt"
fi
if missing external_data/crisprHAL/data/WT-SpCas9_training_data.csv \
   || missing external_data/crisprHAL/data/WT-SpCas9_testing_data.csv; then
  if [ "$HAL_FULL" = 1 ]; then
    clone_pinned external_data/crisprHAL "$CRISPRHAL_URL" "$CRISPRHAL_PIN"
  else
    for f in WT-SpCas9_training_data.csv WT-SpCas9_testing_data.csv; do
      fetch_raw "external_data/crisprHAL/data/$f" "$CRISPRHAL_RAW/$CRISPRHAL_PIN/data/$f"
    done
  fi
fi

# 1.2 PRECISE-1K's gene table, the one file of it the curated index reads
if missing external_data/precise1k/data/annotation/gene_info.csv; then
  fetch_raw external_data/precise1k/data/annotation/gene_info.csv \
            "$PRECISE1K_RAW/$PRECISE1K_PIN/data/annotation/gene_info.csv"
fi

# 1.3 the table that ships in this repository
if missing data/reference/dinucleotide_shape_scales.tsv; then
  say "  copying sgrna/features/dinucleotide_shape_scales.tsv"
  place data/reference/dinucleotide_shape_scales.tsv "$HERE/sgrna/features/dinucleotide_shape_scales.tsv"
fi

# 1.4 the published matrix, which only you can supply -- and the route that does without it
NO_MATRIX=0
if missing data/raw/ecoli_feature_matrix.csv && [ -z "$MATRIX" ]; then
  NO_MATRIX=1
  say "  no published matrix (none given, none in place): the curated route"
  for f in qct_lookup_tables.json v_column_mapping.json; do
    if [ ! -f "$PROJECT/data/interim/$f" ]; then
      say "    copying sgrna/build/$f into data/interim/"
      place "data/interim/$f" "$HERE/sgrna/build/$f"
    elif ! cmp -s "$PROJECT/data/interim/$f" "$HERE/sgrna/build/$f"; then
      # a copy that a build wrote is the authoritative one, so it is kept; only say that the two are not the same file
      say "    note: data/interim/$f is there and is not the copy in sgrna/build/ -- keeping it (steps 1.2 and 1.3 write it)"
    fi
  done
fi
if [ "$NO_MATRIX" = 0 ] && missing data/raw/ecoli_feature_matrix.csv; then
  mkdir -p "$PROJECT/data/raw"
  case "$MATRIX" in
    http://*|https://*)
      say "  fetching the published matrix (198 MB)"
      curl -fL --retry 3 --retry-delay 2 -o "$PROJECT/data/raw/ecoli_feature_matrix.csv.part" "$MATRIX"
      mv "$PROJECT/data/raw/ecoli_feature_matrix.csv.part" "$PROJECT/data/raw/ecoli_feature_matrix.csv" ;;
    *)
      [ -f "$MATRIX" ] || die "--matrix $MATRIX is neither an http(s) URL nor a file"
      say "  copying the published matrix from $MATRIX"
      cp "$MATRIX" "$PROJECT/data/raw/ecoli_feature_matrix.csv" ;;
  esac
fi

# 1.5 verify them all, and refuse to build on an input that is not the one the results came from
BAD=0; N_OK=0
while IFS= read -r line; do
  [ -n "$line" ] || continue
  path="${line%%|*}"; want="$(echo "$line" | cut -d'|' -f2)"
  st="$(state_of "$path" "$want")"
  if [ "$st" = ok ]; then N_OK=$((N_OK+1)); continue; fi
  # on the curated route the published matrix is the one input allowed to be absent
  if [ "$NO_MATRIX" = 1 ] && [ "$path" = data/raw/ecoli_feature_matrix.csv ] && [ "$st" = missing ]; then continue; fi
  say "  $st: $path"; BAD=1
done <<EOF
$INPUTS
EOF
[ "$BAD" = 0 ] || die "an input is missing or is not the file the stored results were made with; ./run_bootstrap.sh --check lists them all"
say "  $N_OK of 7 inputs verified by SHA-256$([ "$NO_MATRIX" = 1 ] && echo " (the published matrix is the one left out)")"

[ "$INPUTS_ONLY" = 0 ] || { say ""; say "inputs only: stopping before the build. Next: ./run_bootstrap.sh"; exit 0; }

# --------------------------------------------------------- 2. the interpreter

pip_line() {    # the pinned `pip install` line of a README, so the versions live in one place
  local file="$1" first="$2" line
  line="$(grep -m1 "^pip install $first==" "$file" || true)"
  [ -n "$line" ] || die "no 'pip install $first==...' line in $file -- the versions are read from there, not written in this script"
  echo "$line"
}

if [ -n "${PY:-}" ]; then
  [ -x "$PY" ] || die "PY=$PY is not an executable"
  say "interpreter: $PY (from PY; no .venv made)"
else
  if [ ! -x "$PROJECT/.venv/bin/python" ]; then
    need python3
    say "making $PROJECT/.venv with $(python3 --version)"
    python3 -m venv "$PROJECT/.venv"
  else
    say "interpreter: $PROJECT/.venv/bin/python (already there)"
  fi
  PY="$PROJECT/.venv/bin/python"
  "$PY" -m pip install --quiet --upgrade pip
  say "installing the five packages the build needs"
  # shellcheck disable=SC2046
  "$PY" -m pip install --quiet $(pip_line "$FORK/README.md" numpy | sed 's/^pip install //')
  if [ "$FULL" = 1 ]; then
    say "installing the eight further packages of Part 0 (torch is the large one)"
    "$PY" -m pip install --quiet $(pip_line "$HERE/README.md" lightgbm | sed 's/^pip install //')
  fi
fi
export PY

# --------------------------------------------------------- 3. the build steps

if [ "$NO_MATRIX" = 1 ]; then
  case " $STEPS " in
    *" index "*|*" decode "*|*" cache "*)
      if [ "$STEPS" = "index decode curated features models check" ]; then      # the default: drop what needs the matrix
        STEPS="curated features models check"
        say "steps: 1.4 to 1.7 (1.2 and 1.3 learn their tables from the published matrix, and ship built instead)"
      else
        die "--steps asked for a step that reads the published matrix (index, decode or cache) and there is none; pass --matrix, or ask for steps among: curated features models check"
      fi ;;
  esac
fi

run_step() {    # run_step <name> <module> [args...]
  local name="$1"; shift
  say ""
  say "--- $name: ./run_ext.sh $*"
  "$HERE/run_ext.sh" "$@"
}

for step in $STEPS; do
  case "$step" in
    index)    run_step "1.2 locate the 13,880 published guides" sgrna.build.build_guide_index ;;
    decode)   run_step "1.3 map the V columns onto k-mers"      sgrna.build.decode_v_columns ;;
    curated)  run_step "1.4 locate and featurise the curated guides" sgrna.build.curated_matrix ;;
    features) run_step "1.5 family A for the curated guides"    sgrna.build.build_features --cohort curated --families a_flank ;;
    models)   run_step "1.6 fit the shipped models"             sgrna.design.train_model ;;
    check)    run_step "1.7 check the design tool"              sgrna.design.check_design ;;
    cache)    run_step "2.1 the published matrix as a .npy"     sgrna.build.build_matrix --cache ;;
    *) die "unknown step '$step' (one of: $STEP_NAMES)" ;;       # unreachable: the list is checked before any step runs
  esac
done

say ""
say "done. $PROJECT/data/interim/ now holds $(ls -1 "$PROJECT/data/interim" | wc -l | tr -d ' ') entries."
case " $STEPS " in *" models "*)
  if [ -n "$(git -C "$HERE" status --porcelain models 2>/dev/null)" ]; then
    say "NOTE: models/ differs from the committed files -- the rebuild should be byte for byte (README.md Part 1.6); 'git -C $HERE diff --stat models' says what moved."
  else
    say "models/: the four shipped files came out byte for byte the committed ones."
  fi ;;
esac
say ""
if [ "$NO_MATRIX" = 1 ]; then
  say ""
  say "Built without the published matrix, so these do not exist here: data/interim/{guide_index.csv,base_X.npy,"
  say "qct_columns.csv}, the in_published flag of expanded_meta.json, and whatever reads them (compare.headtohead,"
  say "the published-frame anchor of Part 2.1). The curated cohort, the models and the design tool are complete."
fi
say ""
say "What this does NOT fetch: the external tracks families B, D2, E and G need (CRISPRoff, GapR-seq, Hi-C, RegulonDB),"
say "the transfer cohorts and the human matrix, crisprHAL's own weights (--crisprhal-full), the TensorFlow environment"
say "of Part 3, and Docker/Open MPI. Those are named, with where they came from, in <project>/external_data/README.md"
say "and in each module's header."
say ""
say "Next, on this machine:"
say "  ./run_ext.sh sgrna.design.design_guide --genome <fasta> --cut-site <coordinate>   # the design tool"
say "  ./run_ext.sh sgrna.interpret.importance --parts positions --steps audit           # rewrites its stored result"
say "  ./run_ext.sh sgrna.cohorts.curated_ablation --help                                # the curated-cohort experiments"
say ""
say "./run_audit.sh will NOT run here: it reads interim files of the human, transfer and post-freeze cohorts that this"
say "script does not build (the first it asks for is data/interim/post_freeze/human/decoded.csv), so run the audit"
say "where the whole of data/ is."
