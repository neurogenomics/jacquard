#!/usr/bin/env bash
# Versioned Imperial College London HPC launcher for neurogenomics/jacquard.
#
# Portable, cold-start safe launcher supporting both CX3 (PBS Pro) and HX2 (Slurm),
# optional 1 March 2027 RDF-Active stage-in/stage-out via `rclone copy --checksum`, and
# automatic Seqera Platform monitoring via `$TOWER_ACCESS_TOKEN`.
#
# Key guarantees:
#   1. Enforces `sctip-<DDMMYYYY>-<name>` delivery folder naming with calendar-date validation.
#   2. Verifies `MD5.txt` checksums across delivered FASTQ files prior to submission.
#   3. Auto-detects carmack R1 chemistry (`carmack_custom_seq_1_0` vs `carmack_custom_seq_1_0_primd`),
#      verifies R1/R2 mate header synchronization, and flags NovaSeq poly-G R2 dark cycles.
#   4. Tags output directories deterministically as `jacquard_v<semver>` so downstream SemVer
#      run selection never sorts by random commit hashes.
#   5. Zero hardcoded personal paths: work and cache roots derive from `$EPHEMERAL` / `$WORK`.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

DELIVERY_DIR=""
SAMPLESHEET=""
OUTDIR_ROOT=""
WORK_ROOT="${EPHEMERAL:-${WORK:-${PWD}}}/jacquard_work"
CLUSTER="auto"
CHEMISTRY="auto"
VERSION_TAG=""
FASTA=""
GTF=""
STAR_INDEX=""
BOWTIE2_INDEX=""
RDF_IN=""
RDF_OUT=""
SKIP_MD5=0
FORCE="${FORCE:-0}"
DRY_RUN=0
EXTRA_NF_ARGS=()

usage() {
    cat <<'EOF'
Usage: scripts/launch_imperial_hpc.sh --delivery-dir <path/to/sctip-DDMMYYYY-name> --outdir-root <dir> [options] [-- <extra nextflow args>]

Required:
  --delivery-dir <dir>     Delivery directory named sctip-<DDMMYYYY>-<name> (or local staging target for --rdf-in)
  --outdir-root <dir>      Parent processed-data directory; writes to <outdir-root>/<delivery>/jacquard_v<semver>/

Options:
  --samplesheet <csv>      Pre-built samplesheet.csv (auto-generated in work dir if omitted)
  --cluster <cx3|hx2|auto> Imperial cluster profile: cx3 (PBS Pro) or hx2 (Slurm) [default: auto]
  --chemistry <name|auto>  carmack chemistry or 'auto' to detect from R1 FASTQ motifs [default: auto]
  --version-tag <semver>   Explicit SemVer tag (e.g. 0.2.0 -> jacquard_v0.2.0); defaults to repo version.txt
  --work-root <dir>        Nextflow work root [default: ${EPHEMERAL:-${WORK:-$PWD}}/jacquard_work]
  --fasta <path>           Genome FASTA path
  --gtf <path>             Gene annotation GTF path
  --star-index <dir>       Prebuilt STAR index directory
  --bowtie2-index <dir>    Prebuilt Bowtie 2 index directory
  --rdf-in <remote:path>   Stage raw delivery in from non-mounted RDF-Active via rclone (>=1.74.4) before preflight
  --rdf-out <remote:path>  Copy completed output folder back to RDF-Active via rclone (--checksum) after SUCCESS
  --skip-md5               Skip MD5.txt verification (for pre-verified subsets only)
  --force                  Allow re-running when <outdir>/SUCCESS already exists (or set FORCE=1)
  --dry-run                Run all preflight validations and print the resolved Nextflow command without launching
  -h, --help               Show this help text
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --delivery-dir) DELIVERY_DIR="$2"; shift 2 ;;
        --samplesheet) SAMPLESHEET="$2"; shift 2 ;;
        --outdir-root) OUTDIR_ROOT="$2"; shift 2 ;;
        --work-root) WORK_ROOT="$2"; shift 2 ;;
        --cluster) CLUSTER="$2"; shift 2 ;;
        --chemistry) CHEMISTRY="$2"; shift 2 ;;
        --version-tag) VERSION_TAG="$2"; shift 2 ;;
        --fasta) FASTA="$2"; shift 2 ;;
        --gtf) GTF="$2"; shift 2 ;;
        --star-index) STAR_INDEX="$2"; shift 2 ;;
        --bowtie2-index) BOWTIE2_INDEX="$2"; shift 2 ;;
        --rdf-in) RDF_IN="$2"; shift 2 ;;
        --rdf-out) RDF_OUT="$2"; shift 2 ;;
        --skip-md5) SKIP_MD5=1; shift ;;
        --force) FORCE=1; shift ;;
        --dry-run) DRY_RUN=1; shift ;;
        -h|--help) usage; exit 0 ;;
        --) shift; EXTRA_NF_ARGS+=("$@"); break ;;
        *) echo "ERROR: Unrecognised option '$1'" >&2; usage >&2; exit 2 ;;
    esac
done

if [[ -z "${DELIVERY_DIR}" || -z "${OUTDIR_ROOT}" ]]; then
    echo "ERROR: Both --delivery-dir and --outdir-root are required." >&2
    usage >&2
    exit 2
fi

PYTHON_BIN="${PYTHON_BIN:-python3}"
if ! command -v "${PYTHON_BIN}" >/dev/null 2>&1; then
    echo "ERROR: python3 is required on PATH (activate the 'jac' conda/pixi environment first)." >&2
    exit 1
fi

check_rclone_hygiene() {
    if [[ -n "${RCLONE_CONFIG_PASS:-}" ]]; then
        echo "ERROR: RCLONE_CONFIG_PASS must not be exported in shared HPC environments." >&2
        exit 1
    fi
    if ! command -v rclone >/dev/null 2>&1; then
        echo "ERROR: rclone (>=1.74.4) is required for RDF-Active transfers (--rdf-in / --rdf-out)." >&2
        exit 1
    fi
    local rclone_ver
    rclone_ver="$(rclone version | head -n 1 | sed -E 's/^rclone v([0-9]+\.[0-9]+\.[0-9]+).*/\1/')"
    "${PYTHON_BIN}" - "${rclone_ver}" <<'PY'
import sys

raw = sys.argv[1].strip()
parts = tuple(int(x) for x in raw.split(".")[:3])
if parts < (1, 74, 4):
    raise SystemExit(f"ERROR: rclone {raw} is older than 1.74.4 (Imperial RCS minimum for RDF-Active SMB).")
PY
}

if [[ -n "${RDF_IN}" || -n "${RDF_OUT}" ]]; then
    check_rclone_hygiene
fi

if [[ -n "${RDF_IN}" ]]; then
    mkdir -p "${DELIVERY_DIR}"
    if [[ "${DRY_RUN}" -eq 1 ]]; then
        echo "[dry-run] rclone copy --checksum --links=false \"${RDF_IN}\" \"${DELIVERY_DIR}\""
    else
        rclone copy --checksum --links=false "${RDF_IN}" "${DELIVERY_DIR}"
    fi
fi

if [[ ! -d "${DELIVERY_DIR}" ]]; then
    echo "ERROR: Delivery directory does not exist: ${DELIVERY_DIR}" >&2
    exit 1
fi

DELIVERY_ABS="$(cd "${DELIVERY_DIR}" && pwd)"
DELIVERY_NAME="$(basename "${DELIVERY_ABS}")"

# Resolve cluster profile
if [[ "${CLUSTER}" == "auto" ]]; then
    if command -v sbatch >/dev/null 2>&1; then
        NF_PROFILE="imperial_hx2"
    elif command -v qsub >/dev/null 2>&1; then
        NF_PROFILE="imperial_cx3"
    else
        NF_PROFILE="imperial_cx3"
    fi
elif [[ "${CLUSTER}" == "cx3" || "${CLUSTER}" == "imperial_cx3" ]]; then
    NF_PROFILE="imperial_cx3"
elif [[ "${CLUSTER}" == "hx2" || "${CLUSTER}" == "imperial_hx2" ]]; then
    NF_PROFILE="imperial_hx2"
else
    echo "ERROR: --cluster must be one of cx3, hx2, or auto (got '${CLUSTER}')." >&2
    exit 2
fi

# Resolve SemVer tag (`jacquard_v<semver>`)
if [[ -z "${VERSION_TAG}" ]]; then
    if [[ -f "${REPO_ROOT}/version.txt" ]]; then
        VERSION_TAG="$(tr -d '[:space:]' < "${REPO_ROOT}/version.txt")"
    else
        VERSION_TAG="0.1.0"
    fi
fi
VERSION_CLEAN="${VERSION_TAG#jacquard_}"
VERSION_CLEAN="${VERSION_CLEAN#v}"
if [[ ! "${VERSION_CLEAN}" =~ ^[0-9]+\.[0-9]+\.[0-9]+([.-][0-9A-Za-z.-]+)?$ ]]; then
    echo "ERROR: Invalid SemVer version tag '${VERSION_TAG}' (expected MAJOR.MINOR.PATCH)." >&2
    exit 2
fi
JACQUARD_TAG="jacquard_v${VERSION_CLEAN}"

RUN_OUTDIR="${OUTDIR_ROOT%/}/${DELIVERY_NAME}/${JACQUARD_TAG}"
RUN_WORKDIR="${WORK_ROOT%/}/${DELIVERY_NAME}/${JACQUARD_TAG}"

if [[ -f "${RUN_OUTDIR}/SUCCESS" && "${FORCE}" != "1" ]]; then
    echo "ERROR: ${RUN_OUTDIR}/SUCCESS already exists. Pass --force (or FORCE=1) to rerun." >&2
    exit 1
fi

mkdir -p "${RUN_OUTDIR}" "${RUN_WORKDIR}"
if [[ -z "${SAMPLESHEET}" ]]; then
    SAMPLESHEET="${RUN_OUTDIR}/samplesheet.csv"
    AUTO_SAMPLESHEET=1
else
    AUTO_SAMPLESHEET=0
fi

PREFLIGHT_JSON="${RUN_OUTDIR}/preflight_manifest.json"

"${PYTHON_BIN}" - "${DELIVERY_ABS}" "${DELIVERY_NAME}" "${SAMPLESHEET}" "${AUTO_SAMPLESHEET}" "${CHEMISTRY}" "${SKIP_MD5}" "${PREFLIGHT_JSON}" <<'PY'
import csv
import datetime
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

delivery_dir = Path(sys.argv[1])
delivery_name = sys.argv[2]
samplesheet_path = Path(sys.argv[3])
auto_samplesheet = sys.argv[4] == "1"
requested_chem = sys.argv[5]
skip_md5 = sys.argv[6] == "1"
preflight_out = Path(sys.argv[7])

PRIMER_D = "TTCCAGACCGACAAGTTAAGCC"
PRIMER_C = "TGTGTATAAGGACCTCGTTGCC"
PRIMER_A = "ATGGAAGCCGACGAATTAGACC"
TN5_ME = "AGATGTGTATAAGAGACAG"

m = re.fullmatch(r"sctip-(\d{2})(\d{2})(\d{4})-([A-Za-z0-9][A-Za-z0-9_-]*)", delivery_name)
if not m:
    raise SystemExit(
        f"ERROR: Delivery folder '{delivery_name}' must match 'sctip-<DDMMYYYY>-<name>' "
        "(e.g. 'sctip-30112026-SK728')."
    )
day, month, year, label = int(m.group(1)), int(m.group(2)), int(m.group(3)), m.group(4)
try:
    iso_date = datetime.date(year, month, day).isoformat()
except ValueError as exc:
    raise SystemExit(f"ERROR: Invalid calendar date in '{delivery_name}': {exc}")

md5_verified = 0
md5_manifest_used = None
if not skip_md5:
    candidates = [
        delivery_dir / "MD5.txt",
        delivery_dir / "01.RawData" / "MD5.txt",
        *sorted(delivery_dir.glob("*/MD5.txt")),
    ]
    md5_file = next((c for c in candidates if c.is_file()), None)
    if md5_file is None:
        raise SystemExit(f"ERROR: No MD5.txt found under {delivery_dir} (pass --skip-md5 only if pre-verified).")
    md5_manifest_used = str(md5_file)
    for lineno, raw in enumerate(md5_file.read_text(encoding="utf-8", errors="replace").splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        if len(parts) != 2 or not re.fullmatch(r"[0-9a-fA-F]{32}", parts[0]):
            raise SystemExit(f"ERROR: Malformed MD5.txt line {lineno} in {md5_file}: {raw!r}")
        expected = parts[0].lower()
        rel = parts[1].strip().lstrip("*").strip()
        target = md5_file.parent / rel
        if not target.is_file():
            alt = delivery_dir / rel
            if alt.is_file():
                target = alt
            else:
                raise SystemExit(f"ERROR: File listed in MD5.txt is missing: {rel}")
        digest = hashlib.md5(target.read_bytes()).hexdigest().lower()
        if digest != expected:
            raise SystemExit(f"ERROR: MD5 mismatch for {rel}: expected {expected}, got {digest}")
        md5_verified += 1
    if md5_verified == 0:
        raise SystemExit(f"ERROR: MD5.txt at {md5_file} had zero verifiable entries.")


def hamming_le(seq: str, motif: str, max_dist: int = 2) -> bool:
    if len(seq) != len(motif):
        return False
    mm = 0
    for a, b in zip(seq, motif):
        if a != b:
            mm += 1
            if mm > max_dist:
                return False
    return True


def strip_mate(hdr: str) -> str:
    tok = hdr.strip().split()[0]
    if tok.startswith("@"):
        tok = tok[1:]
    if tok.endswith(("/1", "/2")):
        tok = tok[:-2]
    return tok


pair_patterns = (
    re.compile(r"^(?P<stem>.+?)_R(?P<mate>[12])(?P<tail>_001)?\.(?P<ext>fastq\.gz|fq\.gz)$"),
    re.compile(r"^(?P<stem>.+?)_(?P<mate>[12])\.(?P<ext>fastq\.gz|fq\.gz)$"),
)

rows = []
if auto_samplesheet:
    fastqs = sorted(
        p for p in delivery_dir.rglob("*")
        if p.is_file() and (p.name.endswith(".fastq.gz") or p.name.endswith(".fq.gz"))
    )
    if not fastqs:
        raise SystemExit(f"ERROR: No .fastq.gz or .fq.gz files discovered under {delivery_dir}")
    buckets = {}
    for fq in fastqs:
        matched = False
        for pat in pair_patterns:
            pm = pat.match(fq.name)
            if pm:
                key = (fq.parent, pm.group("stem"))
                mate = pm.group("mate")
                slot = buckets.setdefault(key, {})
                if mate in slot:
                    raise SystemExit(f"ERROR: Duplicate R{mate} FASTQ for stem {pm.group('stem')} in {fq.parent}")
                slot[mate] = fq.resolve()
                matched = True
                break
        if not matched:
            raise SystemExit(f"ERROR: Unrecognised FASTQ filename: {fq}")
    for (parent, stem), pair in sorted(buckets.items(), key=lambda item: (str(item[0][0]), item[0][1])):
        if "1" not in pair or "2" not in pair:
            raise SystemExit(f"ERROR: Unpaired FASTQ stem '{stem}' in {parent}")
        if parent != delivery_dir and parent.name not in ("01.RawData", "raw", "fastqs"):
            sample_id = re.sub(r"\s+", "_", parent.name)
        else:
            sample_id = re.sub(r"_S\d+_L\d+$|_L\d+$|_[A-Z0-9]{7,}_L\d+$", "", stem)
            sample_id = re.sub(r"\s+", "_", sample_id)
        rows.append((sample_id, str(pair["1"]), str(pair["2"])))
    with open(samplesheet_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["sample", "fastq_1", "fastq_2"])
        writer.writerows(rows)
else:
    if not samplesheet_path.is_file():
        raise SystemExit(f"ERROR: Samplesheet not found: {samplesheet_path}")
    with open(samplesheet_path, encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for r in reader:
            rows.append((r["sample"].strip(), r["fastq_1"].strip(), r["fastq_2"].strip()))
    if not rows:
        raise SystemExit(f"ERROR: Samplesheet {samplesheet_path} contains no rows.")

detected_chems = set()
pair_diagnostics = []
for sample_id, fq1_s, fq2_s in rows:
    fq1, fq2 = Path(fq1_s), Path(fq2_s)
    if not fq1.is_file() or not fq2.is_file():
        raise SystemExit(f"ERROR: Missing FASTQ in samplesheet for {sample_id}: {fq1} / {fq2}")
    n = 0
    hits_1_0 = 0
    hits_primd = 0
    polyg_r2 = 0
    empty_r1 = 0
    with gzip.open(fq1, "rt", encoding="utf-8", errors="replace") as h1, gzip.open(
        fq2, "rt", encoding="utf-8", errors="replace"
    ) as h2:
        while n < 1000:
            hdr1 = h1.readline()
            hdr2 = h2.readline()
            if not hdr1 and not hdr2:
                break
            if bool(hdr1) != bool(hdr2):
                raise SystemExit(f"ERROR: Mate count mismatch between {fq1.name} and {fq2.name}")
            s1, p1, q1 = h1.readline().strip().upper(), h1.readline(), h1.readline().strip()
            s2, p2, q2 = h2.readline().strip().upper(), h2.readline(), h2.readline().strip()
            if not (p1.startswith("+") and p2.startswith("+")) or len(s1) != len(q1) or len(s2) != len(q2):
                raise SystemExit(f"ERROR: Malformed FASTQ record at read {n + 1} in {sample_id}")
            if strip_mate(hdr1) != strip_mate(hdr2):
                raise SystemExit(f"ERROR: Mate ID desynchronisation at read {n + 1} in {sample_id}")
            n += 1
            if len(s1) >= 54 and hamming_le(s1[0:22], PRIMER_D) and hamming_le(s1[32:54], PRIMER_C):
                hits_primd += 1
            elif (len(s1) >= 32 and hamming_le(s1[10:32], PRIMER_C)) or (
                len(s1) >= 64 and hamming_le(s1[42:64], PRIMER_A)
            ):
                hits_1_0 += 1
            if len(s1) < 90 or (TN5_ME in s1[:95] and len(s1) <= 112):
                empty_r1 += 1
            if s2 and ((s2.count("G") / len(s2)) >= 0.80 or ("G" * 20 in s2[-50:] and (s2.count("G") / len(s2)) >= 0.65)):
                polyg_r2 += 1
    if n == 0:
        raise SystemExit(f"ERROR: Empty FASTQ pair for sample {sample_id}")
    f_1_0 = hits_1_0 / n
    f_primd = hits_primd / n
    if f_primd >= 0.5 and f_primd > f_1_0:
        chem = "carmack_custom_seq_1_0_primd"
    elif f_1_0 >= 0.5:
        chem = "carmack_custom_seq_1_0"
    else:
        chem = "unknown"
    detected_chems.add(chem)
    pair_diagnostics.append(
        {
            "sample": sample_id,
            "fastq_1": str(fq1),
            "fastq_2": str(fq2),
            "sampled_reads": n,
            "detected_chemistry": chem,
            "frac_1_0": round(f_1_0, 4),
            "frac_1_0_primd": round(f_primd, 4),
            "r2_polyg_frac": round(polyg_r2 / n, 4),
            "empty_construct_frac": round(empty_r1 / n, 4),
        }
    )

if requested_chem == "auto":
    known = sorted(c for c in detected_chems if c != "unknown")
    if len(known) > 1:
        raise SystemExit(
            f"ERROR: Mixed chemistries detected in {delivery_name} ({known}); split into per-chemistry samplesheets or pass --chemistry explicitly."
        )
    if len(known) == 0:
        raise SystemExit(
            f"ERROR: Could not auto-detect a supported carmack chemistry in {delivery_name}; inspect R1 layout or pass --chemistry."
        )
    resolved_chem = known[0]
else:
    resolved_chem = requested_chem

manifest = {
    "delivery_name": delivery_name,
    "iso_date": iso_date,
    "label": label,
    "md5_manifest": md5_manifest_used,
    "md5_verified_files": md5_verified,
    "samplesheet": str(samplesheet_path.resolve()),
    "resolved_chemistry": resolved_chem,
    "pairs": pair_diagnostics,
}
preflight_out.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
PY

RESOLVED_CHEMISTRY="$("${PYTHON_BIN}" -c 'import json,sys; print(json.load(open(sys.argv[1]))["resolved_chemistry"])' "${PREFLIGHT_JSON}")"

NF_CMD=(
    nextflow run "${REPO_ROOT}/main.nf"
    -profile "${NF_PROFILE}"
    -work-dir "${RUN_WORKDIR}"
    --input "${SAMPLESHEET}"
    --chemistry "${RESOLVED_CHEMISTRY}"
    --outdir "${RUN_OUTDIR}"
)

[[ -n "${FASTA}" ]] && NF_CMD+=(--fasta "${FASTA}")
[[ -n "${GTF}" ]] && NF_CMD+=(--gtf "${GTF}")
[[ -n "${STAR_INDEX}" ]] && NF_CMD+=(--star_index "${STAR_INDEX}")
[[ -n "${BOWTIE2_INDEX}" ]] && NF_CMD+=(--bowtie2_index "${BOWTIE2_INDEX}")
if [[ ${#EXTRA_NF_ARGS[@]} -gt 0 ]]; then
    NF_CMD+=("${EXTRA_NF_ARGS[@]}")
fi

if [[ "${DRY_RUN}" -eq 1 ]]; then
    echo "Preflight passed for ${DELIVERY_NAME}"
    echo "  profile       : ${NF_PROFILE}"
    echo "  chemistry     : ${RESOLVED_CHEMISTRY}"
    echo "  jacquard_tag  : ${JACQUARD_TAG}"
    echo "  samplesheet   : ${SAMPLESHEET}"
    echo "  outdir        : ${RUN_OUTDIR}"
    echo "  workdir       : ${RUN_WORKDIR}"
    printf '  command       :'
    printf ' %q' "${NF_CMD[@]}"
    printf '\n'
    exit 0
fi

STARTED_AT="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
"${NF_CMD[@]}"
ENDED_AT="$(date -u +%Y-%m-%dT%H:%M:%SZ)"

# Emit upstream QC ledger, 4-bucket rRNA summary, molecule histograms, QC_FLAGS.tsv, and ExecutionReceipt
"${PYTHON_BIN}" "${REPO_ROOT}/bin/tipseq_upstream_qc.py" \
    --run-dir "${RUN_OUTDIR}" \
    --samplesheet "${SAMPLESHEET}" \
    --run-id "${DELIVERY_NAME}" \
    --code-version "${JACQUARD_TAG}" \
    --started-at "${STARTED_AT}" \
    --ended-at "${ENDED_AT}" \
    --out-dir "${RUN_OUTDIR}/upstream_qc"

printf "delivery\tjacquard_tag\tprofile\tchemistry\tstarted_at\tended_at\n%s\t%s\t%s\t%s\t%s\t%s\n" \
    "${DELIVERY_NAME}" "${JACQUARD_TAG}" "${NF_PROFILE}" "${RESOLVED_CHEMISTRY}" "${STARTED_AT}" "${ENDED_AT}" \
    > "${RUN_OUTDIR}/jacquard_run.tsv"

touch "${RUN_OUTDIR}/SUCCESS"

if [[ -n "${RDF_OUT}" ]]; then
    rclone copy --checksum --links=false "${RUN_OUTDIR}" "${RDF_OUT%/}/${DELIVERY_NAME}/${JACQUARD_TAG}"
fi
