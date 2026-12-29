FROM community.wave.seqera.io/library/bowtie2_htslib_samtools_pigz@sha256:26758d72855cd44c475c24360f2cdcc2120955e182c680427c5d099a06b1423e
COPY --chmod=0755 bowtie2 bowtie2-align-s bowtie2-align-s-v256 bowtie2-align-l bowtie2-align-l-v256 /opt/align-a1a9401/
# The module runtime can prepend its conda directory even when PATH is set in the image.
COPY --chmod=0755 dispatch /opt/conda/bin/bowtie2
LABEL org.opencontainers.image.revision="a1a9401bfc955605feb7f36476fbe59bc6a80487"
