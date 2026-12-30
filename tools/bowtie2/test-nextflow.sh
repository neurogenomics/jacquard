#!/usr/bin/env bash
# Validate the binary actually selected inside the unmodified module.
set -euo pipefail
config=${1:?Supply the absolute path to the generated Docker config}
cd "$(dirname "$0")/../.."
mkdir -p work
root=$(mktemp -d "$PWD/work/align.XXXXXXXX")
stock=community.wave.seqera.io/library/bowtie2_htslib_samtools_pigz@sha256:26758d72855cd44c475c24360f2cdcc2120955e182c680427c5d099a06b1423e
python3 tools/bowtie2/fixture.py "$root"
mkdir "$root/s" "$root/l"
docker run --platform linux/amd64 --rm --network none --user "$(id -u):$(id -g)" \
    -v "$root:/test" -w /test --entrypoint /bin/bash "$stock" -ec '
    bowtie2-build --quiet ref.fa s/ref
    bowtie2-build --quiet --large-index ref.fa l/ref'
cat > "$root/main.nf" <<'NF'
include { BOWTIE2_ALIGN } from '../../modules/nf-core/bowtie2/align/main'
workflow {
    reads = [1, 2].collect { file("${projectDir}/mate${it}.fq.gz", checkIfExists: true) }
    indexes = channel.of('s', 'l').map { kind -> tuple([id: kind], file("${projectDir}/${kind}")) }
    BOWTIE2_ALIGN(
        channel.value(tuple([id: 'check', single_end: false], reads)),
        indexes,
        channel.value(tuple([id: 'fixture'], [])),
        false,
        false
    )
}
NF
for build in stock candidate; do
    for mode in all filtered; do
        args=''
        if [[ $mode == filtered ]]; then args='-q 30 -f 2 -F 780'; fi
        prefix="$root/$build-$mode"
        cat > "$prefix.config" <<CFG
docker.enabled=true
docker.registry='quay.io'
docker.runOptions='--network none'
process {
    cpus=2
    containerOptions='--platform linux/amd64'
    ext.prefix={ meta2.id }
    ext.args='--very-sensitive --no-mixed --no-discordant -X 2000 --reorder'
    ext.args2='$args'
}
CFG
        if [[ $build == candidate ]]; then
            printf "includeConfig '%s'\n" "$config" >> "$prefix.config"
        fi
        nextflow -C "$prefix.config" run "$root/main.nf" -work-dir "$prefix"
        for kind in s l; do
            files=("$prefix"/*/*/"$kind.bam")
            test "${#files[@]}" -eq 1 && test -s "${files[0]}" || exit 1
            bam=${files[0]}
            out="$prefix-$kind"
            docker run --platform linux/amd64 --rm --network none --user "$(id -u):$(id -g)" \
                -v "$bam:/input.bam:ro" --entrypoint samtools "$stock" view -h --no-PG /input.bam > "$out.sam"
            executable=/opt/conda/bin/bowtie2-align
            if [[ $build == candidate ]];then executable=/opt/align-a1a9401/bowtie2-align;fi
            if ! grep '^@PG' "$out.sam" | grep -F "$executable-$kind " >/dev/null; then
                echo "Expected $executable-$kind in the $build BAM program header" >&2
                exit 1
            fi
            grep -v '^@PG' "$out.sam" > "$out.records"
            cp "${bam%.bam}.bowtie2.log" "$out.log"
            if [[ $build == candidate ]]; then
                cmp "$root/stock-$mode-$kind.records" "$out.records"
                cmp "$root/stock-$mode-$kind.log" "$out.log"
            fi
            awk -F '\t' '
                $1=="normal" && $4==101 && $9==180 {normal++}
                $1=="short" && $4==601 && $9==55 {short_pair++}
                $1=="snp" && $4==901 && $9==220 && /NM:i:1([[:space:]]|$)/ {snp++}
                END {exit !(normal==1 && short_pair==1 && snp==1)}
            ' "$out.records"
            names=$'normal\nnormal\nshort\nshort\nsnp\nsnp'
            if [[ $mode == all ]];then names+=$'\nambiguous\nambiguous';fi
            test "$(grep -v '^@' "$out.records" |cut -f1)" = "$names"
        done
    done
done
if [[ -n ${2:-} ]]; then
    for build in stock candidate; do
        image=$stock
        if [[ $build == candidate ]]; then image=$2; fi
        docker run --rm --pull=never --platform linux/amd64 --network none --user "$(id -u):$(id -g)" \
            -v "$root:/test:ro" -w /test --entrypoint /opt/conda/bin/bowtie2 "$image" \
            --local -x s/ref -U clip.fq --no-hd > "$root/$build.clip.sam"
        awk -F '\t' 'END {exit !(NR==1 && $4==1501 && $6=="59S78M")}' "$root/$build.clip.sam"
    done
    cmp "$root/stock.clip.sam" "$root/candidate.clip.sam"
fi
