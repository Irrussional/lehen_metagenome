#!/usr/bin/env bash
set -euo pipefail
# Ensemble binning of one library. The MEGAHIT and metaSPAdes assemblies are each binned with MetaBAT2, CONCOCT and
# MaxBin2 on the reads of the library, and the six bin sets are merged with DAS_Tool.
# Libraries: 0003A, 0009A and the pooled 0039A (T1), 0012A (T2), 0026A (T3), 0031A (T4).
# Usage: binning_per_sample.sh <library>

SAMPLE="${1:?usage: $0 <SAMPLE>}"
THREADS=8
MEM_GB=28

case "${SAMPLE}" in
    0003A|0009A|0039A|0012A|0026A|0031A) ;;
    *) echo "ERROR: unknown library ${SAMPLE}"; exit 1 ;;
esac

OUTROOT="${LEHEN_ROOT:-.}/3_AZA_Final/00_assemblies"
MEGAHIT_ASM="${OUTROOT}/megahit_${SAMPLE}/final.contigs.fa"
SPADES_ASM="${LEHEN_ROOT:-.}/2_JMF_analyses/DRAM/dram_assembly/ASSEMBLY/JMF-2412-08-${SAMPLE}_spades_scaffolds_1000bp.fasta"
READS="${LEHEN_STORE:-.}/sequencing/JMF-2412-08_metagenome_LESP/clean_reads/JMF-2412-08-${SAMPLE}.interleave.fastq.gz"

MASTER_LOG="${OUTROOT}/binning_master.log"
say() { echo "[$(date -Iseconds)] [${SAMPLE}] $*" | tee -a "${MASTER_LOG}"; }

for f in "${MEGAHIT_ASM}" "${SPADES_ASM}" "${READS}"; do
    [[ -s "${f}" ]] || { say "ERROR: missing input ${f}"; exit 1; }
done

say "=============================="
say "BEGIN PIPELINE — ${SAMPLE}"
say "=============================="

source ~/miniconda/etc/profile.d/conda.sh

for ASSEMBLER in megahit spades; do
    case "${ASSEMBLER}" in
        megahit) ASM_SRC="${MEGAHIT_ASM}" ;;
        spades)  ASM_SRC="${SPADES_ASM}" ;;
    esac

    WORKDIR="${OUTROOT}/binning_${SAMPLE}_${ASSEMBLER}"
    mkdir -p "${WORKDIR}"
    ASM_1KB="${WORKDIR}/contigs_1kb.fa"
    BAM="${WORKDIR}/map.sorted.bam"
    LOG="${WORKDIR}/${ASSEMBLER}.log"

    say "--- ${ASSEMBLER} sub-pipeline ---"

    if [[ ! -s "${ASM_1KB}" ]]; then
        say "[${ASSEMBLER}] Step 1: Prep assembly ≥1000 bp + strip header metadata"
        conda activate methanol_env
        reformat.sh in="${ASM_SRC}" out=stdout.fa minlength=1000 overwrite=t 2>>"${LOG}" \
            | sed -E 's/^(>[^ \t]+).*$/\1/' > "${ASM_1KB}"
        conda deactivate
    fi
    NCTG=$(grep -c "^>" "${ASM_1KB}")
    say "[${ASSEMBLER}] assembly: ${NCTG} contigs ≥1000 bp"

    if [[ ! -s "${BAM}" || ! -s "${BAM}.bai" ]]; then
        say "[${ASSEMBLER}] Step 2: BBMap back-map reads"
        conda activate methanol_env
        UNSORTED="${WORKDIR}/map.bam"
        bbmap.sh \
            ref="${ASM_1KB}" in="${READS}" \
            out="${UNSORTED}" \
            interleaved=auto ambiguous=random \
            threads=${THREADS} -Xmx${MEM_GB}g \
            path="${WORKDIR}" overwrite=t 2>&1 | tee -a "${LOG}"
        samtools sort -@ ${THREADS} -o "${BAM}" "${UNSORTED}" 2>&1 | tee -a "${LOG}"
        samtools index -@ ${THREADS} "${BAM}" 2>&1 | tee -a "${LOG}"
        rm -f "${UNSORTED}"
        conda deactivate
    fi

    METABAT_DIR="${WORKDIR}/metabat2_bins"
    DEPTH="${WORKDIR}/depth.txt"
    if [[ "$(ls -1 "${METABAT_DIR}"/*.fa 2>/dev/null | wc -l)" = "0" ]]; then
        say "[${ASSEMBLER}] Step 3: MetaBAT2"
        conda activate metabat_env
        mkdir -p "${METABAT_DIR}"
        [[ -s "${DEPTH}" ]] || jgi_summarize_bam_contig_depths --outputDepth "${DEPTH}" "${BAM}" 2>&1 | tee -a "${LOG}"
        metabat2 -i "${ASM_1KB}" -a "${DEPTH}" -o "${METABAT_DIR}/bin" -t ${THREADS} 2>&1 | tee -a "${LOG}"
        conda deactivate
    fi
    NMB=$(ls -1 "${METABAT_DIR}"/*.fa 2>/dev/null | wc -l)
    say "[${ASSEMBLER}] MetaBAT2: ${NMB} bins"

    CONCOCT_DIR="${WORKDIR}/concoct_bins"
    CONCOCT_OUT="${WORKDIR}/concoct_out"
    if [[ "$(ls -1 "${CONCOCT_DIR}"/*.fa 2>/dev/null | wc -l)" = "0" ]]; then
        say "[${ASSEMBLER}] Step 4: CONCOCT"
        conda activate concoct_env
        mkdir -p "${CONCOCT_DIR}" "${CONCOCT_OUT}"
        [[ -s "${CONCOCT_OUT}/chunks.fa" ]] || cut_up_fasta.py "${ASM_1KB}" -c 10000 -o 0 --merge_last -b "${CONCOCT_OUT}/chunks.bed" > "${CONCOCT_OUT}/chunks.fa"
        [[ -s "${CONCOCT_OUT}/cov.tsv" ]]   || concoct_coverage_table.py "${CONCOCT_OUT}/chunks.bed" "${BAM}" > "${CONCOCT_OUT}/cov.tsv"
        [[ -s "${CONCOCT_OUT}/clustering_gt1000.csv" ]] || \
            concoct --composition_file "${CONCOCT_OUT}/chunks.fa" --coverage_file "${CONCOCT_OUT}/cov.tsv" \
                    -b "${CONCOCT_OUT}/" --length_threshold 1000 --read_length 150 -t ${THREADS} 2>&1 | tee -a "${LOG}"
        merge_cutup_clustering.py "${CONCOCT_OUT}/clustering_gt1000.csv" > "${CONCOCT_OUT}/clustering_merged.csv"
        extract_fasta_bins.py "${ASM_1KB}" "${CONCOCT_OUT}/clustering_merged.csv" --output_path "${CONCOCT_DIR}/"
        conda deactivate
    fi
    NCC=$(ls -1 "${CONCOCT_DIR}"/*.fa 2>/dev/null | wc -l)
    say "[${ASSEMBLER}] CONCOCT: ${NCC} bins"

    MAXBIN_DIR="${WORKDIR}/maxbin2_bins"
    if [[ "$(ls -1 "${MAXBIN_DIR}"/bin.*.fasta 2>/dev/null | wc -l)" = "0" ]]; then
        say "[${ASSEMBLER}] Step 5: MaxBin2"
        mkdir -p "${MAXBIN_DIR}"
        ABUND="${MAXBIN_DIR}/abund.tsv"
        if [[ ! -s "${DEPTH}" ]]; then
            conda activate metabat_env
            jgi_summarize_bam_contig_depths --outputDepth "${DEPTH}" "${BAM}" 2>&1 | tee -a "${LOG}"
            conda deactivate
        fi
        awk 'NR>1 {print $1"\t"$4}' "${DEPTH}" > "${ABUND}"
        conda activate concoct_env
        (cd "${MAXBIN_DIR}" && run_MaxBin.pl -contig "${ASM_1KB}" -abund "${ABUND}" -out bin -thread ${THREADS}) 2>&1 | tee -a "${LOG}"
        conda deactivate
    fi
    NMX=$(ls -1 "${MAXBIN_DIR}"/bin.*.fasta 2>/dev/null | wc -l)
    say "[${ASSEMBLER}] MaxBin2: ${NMX} bins"

    conda activate checkm2_env
    for B in metabat2 concoct maxbin2; do
        case "${B}" in
            metabat2|concoct) BINDIR="${WORKDIR}/${B}_bins"; EXT="fa" ;;
            maxbin2) BINDIR="${WORKDIR}/maxbin2_bins"; EXT="fasta" ;;
        esac
        CM2_DIR="${WORKDIR}/checkm2_${B}"
        if [[ ! -s "${CM2_DIR}/quality_report.tsv" ]]; then
            say "[${ASSEMBLER}] Step 6: CheckM2 on ${B}"
            checkm2 predict --input "${BINDIR}" --output-directory "${CM2_DIR}" \
                            --extension "${EXT}" --threads ${THREADS} --force 2>&1 | tee -a "${LOG}"
        fi
    done
    conda deactivate

    say "[${ASSEMBLER}] sub-pipeline complete"
done

DT_DIR="${OUTROOT}/binning_${SAMPLE}_dastool"
mkdir -p "${DT_DIR}"
COMBINED_ASM="${DT_DIR}/combined_contigs.fa"
DT_BINS_DIR="${DT_DIR}/dastool_out/dastool_DASTool_bins"

if [[ "$(ls -1 "${DT_BINS_DIR}"/*.fa 2>/dev/null | wc -l)" = "0" ]]; then
    say "[dastool] Building combined assembly (MEGAHIT + SPAdes contigs, no renaming)"
    cat "${OUTROOT}/binning_${SAMPLE}_megahit/contigs_1kb.fa" \
        "${OUTROOT}/binning_${SAMPLE}_spades/contigs_1kb.fa" > "${COMBINED_ASM}"

    conda activate concoct_env
    TSV_DIR="${DT_DIR}/contig2bin"
    mkdir -p "${TSV_DIR}"
    for ASSEMBLER in megahit spades; do
        BDIR="${OUTROOT}/binning_${SAMPLE}_${ASSEMBLER}"
        Fasta_to_Contig2Bin.sh -i "${BDIR}/metabat2_bins" -e fa    > "${TSV_DIR}/${ASSEMBLER}_metabat2.tsv"
        Fasta_to_Contig2Bin.sh -i "${BDIR}/concoct_bins"  -e fa    > "${TSV_DIR}/${ASSEMBLER}_concoct.tsv"
        Fasta_to_Contig2Bin.sh -i "${BDIR}/maxbin2_bins"  -e fasta > "${TSV_DIR}/${ASSEMBLER}_maxbin2.tsv"
    done
    say "[dastool] input TSV line counts:"
    for f in "${TSV_DIR}"/*.tsv; do
        say "  $(basename "${f}"): $(wc -l < "${f}")"
    done

    say "[dastool] Running DAS_Tool on 6 bin sets"
    DAS_Tool \
        -i "${TSV_DIR}/megahit_metabat2.tsv,${TSV_DIR}/megahit_concoct.tsv,${TSV_DIR}/megahit_maxbin2.tsv,${TSV_DIR}/spades_metabat2.tsv,${TSV_DIR}/spades_concoct.tsv,${TSV_DIR}/spades_maxbin2.tsv" \
        -l MEGAHIT_MetaBAT2,MEGAHIT_CONCOCT,MEGAHIT_MaxBin2,SPAdes_MetaBAT2,SPAdes_CONCOCT,SPAdes_MaxBin2 \
        -c "${COMBINED_ASM}" \
        -o "${DT_DIR}/dastool_out/dastool" \
        -t ${THREADS} \
        --write_bins --write_bin_evals 2>&1 | tee -a "${DT_DIR}/dastool.log"
    conda deactivate
fi
NDT=$(ls -1 "${DT_BINS_DIR}"/*.fa 2>/dev/null | wc -l)
say "[dastool] DAS_Tool consensus: ${NDT} bins"

DT_CM2="${DT_DIR}/checkm2_dastool"
if [[ ! -s "${DT_CM2}/quality_report.tsv" ]]; then
    say "[dastool] CheckM2 on DAS_Tool consensus"
    conda activate checkm2_env
    checkm2 predict --input "${DT_BINS_DIR}" --output-directory "${DT_CM2}" \
                    --extension fa --threads ${THREADS} --force 2>&1 | tee -a "${DT_DIR}/dastool.log"
    conda deactivate
fi

say "[cleanup] Removing BAMs for ${SAMPLE}"
rm -f "${OUTROOT}/binning_${SAMPLE}_megahit/map.sorted.bam"*
rm -f "${OUTROOT}/binning_${SAMPLE}_spades/map.sorted.bam"*

say "=============================="
say "COMPLETE — ${SAMPLE}"
say "=============================="
