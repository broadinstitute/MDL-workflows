version 1.0

workflow CUDLL_scattered {
    input {
        Array[File]+ input_bams
        Array[File]? input_bais
        File? reference_fasta
        File? reference_fai

        String sample_name
        String barcode_tag = "CB"
        String umi_tag = "UB"
        Float identity = 0.95
        # Pass-1 preset (cudll_local_overlap -x), required: sbx-5p / sbx-3p (one-edit stage + posterior stage, with a calibration file),
        # pb-5p / pb-3p (PacBio, no posterior stage). The preset sets the priming and the UMI rule of both passes; any option of
        # local_overlap_extra_args / cross_locus_extra_args takes precedence.
        String preset
        String? tags
        Boolean no_consensus = false
        Boolean emit_supplementary_alignments = true
        Boolean emit_consensus_sorted = false
        # One gzip table per shard of the UMIs of each chimeric molecule (cudll_cross_locus --fusion-umi-table), for the fusion regroup workflow.
        Boolean emit_fusion_umi_tables = false
        Boolean prune_pg_header_merge_final_bams = false
        String mitochondrial_contig_name = "chrM"

        # No posterior stage (cudll_local_overlap --no-umi-posterior): the one-edit stage of the preset alone, no calibration step. Off by default.
        Boolean no_calibration = false
        # Calibration of the posterior stage (sbx-5p / sbx-3p): a bare pass-1 run (--calib-out) on ONE group gives the file for every shard.
        # Give calibration_file to reuse a file instead (e.g. of another run of the same library).
        File? calibration_file
        Int calibration_shard_index = 0
        File? calibration_cells        # cells of the calibration (default: barcodes with >= calibration_min_umis molecules)
        Int? calibration_min_umis      # default of cudll_local_overlap: 1000
        File? calibration_loci         # 5' only: gene loci (default: connected stretches of overlapping spans)
        Int? calibration_cpu
        Int? calibration_memory_gb
        String? local_overlap_extra_args   # appended to both pass-1 command lines (e.g. "--tags-template-only")
        String? cross_locus_extra_args     # appended to the pass-2 command line (e.g. "--no-overlap-guard")

        Int? cpu
        Int? memory_gb
        Int? local_overlap_mito_cpu
        # Mito-pass memory, in order: local_overlap_mito_memory_gb (all shards) > auto (mito_memory_gb_per_shard, one per BAM) > old default.
        Int? local_overlap_mito_memory_gb
        Boolean local_overlap_mito_memory_auto = true
        Array[Int]? mito_memory_gb_per_shard

        String docker_image_cudll
    }

    Boolean mito_memory_auto_available = local_overlap_mito_memory_auto && defined(mito_memory_gb_per_shard) && length(select_first([mito_memory_gb_per_shard])) == length(input_bams)
    Boolean need_index = !defined(input_bais) || length(select_first([input_bais])) != length(input_bams)
    Boolean preset_needs_calibration = (preset == "sbx-5p" || preset == "sbx-3p") && !no_calibration
    # Pass 2 follows the preset's UMI rule: 3' presets allow one-base indels, 5' presets do not.
    Boolean cross_locus_umi_allow_indel = preset == "sbx-3p" || preset == "pb-3p"

    if (preset_needs_calibration && !defined(calibration_file)) {
        if (need_index) {
            call CreateIndex as CalibrationIndex { input: input_bam = input_bams[calibration_shard_index], docker_image = docker_image_cudll }
        }
        File calibration_bai = if need_index then select_first([CalibrationIndex.bam_index]) else select_first([input_bais])[calibration_shard_index]
        call Calibrate {
            input:
                input_bam = input_bams[calibration_shard_index],
                input_bai = calibration_bai,
                preset = preset,
                barcode_tag = barcode_tag,
                umi_tag = umi_tag,
                mitochondrial_contig_name = mitochondrial_contig_name,
                calibration_cells = calibration_cells,
                calibration_min_umis = calibration_min_umis,
                calibration_loci = calibration_loci,
                cpu = calibration_cpu,
                memory_gb = calibration_memory_gb,
                docker_image = docker_image_cudll
        }
    }
    if (preset_needs_calibration) {
        File? calibration_used = if defined(calibration_file) then calibration_file else Calibrate.calibration_file
    }
    File? calibration = calibration_used

    scatter (bam_idx in range(length(input_bams))) {
        File input_bam = input_bams[bam_idx]
        String shard_prefix = basename(input_bam, ".bam")

        if (need_index) {
            call CreateIndex { input: input_bam = input_bam, docker_image = docker_image_cudll }
        }

        File bam_index = select_first([
            if defined(input_bais) && length(select_first([input_bais])) == length(input_bams)
                then select_first([input_bais])[bam_idx]
                else CreateIndex.bam_index
        ])

        call LocalOverlap as LocalOverlapNonMito {
            input:
                input_bam = input_bam,
                input_bai = bam_index,
                reference_fasta = reference_fasta,
                reference_fai = reference_fai,
                output_prefix = shard_prefix + ".non_mito",
                barcode_tag = barcode_tag,
                umi_tag = umi_tag,
                tags = tags,
                no_consensus = no_consensus,
                preset = preset,
                no_umi_posterior = no_calibration,
                calibration = calibration,
                extra_args = local_overlap_extra_args,
                emit_supplementary_alignments = emit_supplementary_alignments,
                emit_consensus_sorted = emit_consensus_sorted,
                mitochondrial_only = false,
                mitochondrial_contig_name = mitochondrial_contig_name,
                cpu = cpu,
                memory_gb = memory_gb,
                docker_image = docker_image_cudll
        }

        call LocalOverlap as LocalOverlapMito {
            input:
                input_bam = input_bam,
                input_bai = bam_index,
                reference_fasta = reference_fasta,
                reference_fai = reference_fai,
                output_prefix = shard_prefix + ".mito",
                barcode_tag = barcode_tag,
                umi_tag = umi_tag,
                tags = tags,
                no_consensus = no_consensus,
                preset = preset,
                no_umi_posterior = no_calibration,
                calibration = calibration,
                extra_args = local_overlap_extra_args,
                emit_supplementary_alignments = emit_supplementary_alignments,
                emit_consensus_sorted = emit_consensus_sorted,
                mitochondrial_only = true,
                mitochondrial_contig_name = mitochondrial_contig_name,
                cpu = select_first([local_overlap_mito_cpu, 4]),
                memory_gb = if defined(local_overlap_mito_memory_gb) then local_overlap_mito_memory_gb else if mito_memory_auto_available then select_first([mito_memory_gb_per_shard])[bam_idx] else if defined(local_overlap_mito_cpu) then select_first([local_overlap_mito_cpu]) * 8 else if defined(memory_gb) then memory_gb * 8 else 32,
                docker_image = docker_image_cudll
        }

        call MergeTagSortedBams as MergeShardConsensusBams {
            input:
                bams = [LocalOverlapNonMito.consensus_bam, LocalOverlapMito.consensus_bam],
                sort_tag = barcode_tag,
                prune_pg_header = prune_pg_header_merge_final_bams,
                output_name = shard_prefix + ".consensus.bam"
        }

        if (emit_consensus_sorted) {
            call MergeFinalBams as MergeShardConsensusSortedBams {
                input:
                    bams = [select_first([LocalOverlapNonMito.consensus_sorted_bam]), select_first([LocalOverlapMito.consensus_sorted_bam])],
                    output_name = shard_prefix + ".consensus.sorted.bam"
            }
        }

        call CrossLocus {
            input:
                consensus_bam = MergeShardConsensusBams.output_bam,
                output_prefix = shard_prefix,
                barcode_tag = barcode_tag,
                umi_tag = umi_tag,
                identity = identity,
                umi_allow_indel = cross_locus_umi_allow_indel,
                emit_fusion_umi_table = emit_fusion_umi_tables,
                extra_args = cross_locus_extra_args,
                cpu = cpu,
                memory_gb = memory_gb,
                docker_image = docker_image_cudll
        }
    }

    call MergeFinalBams {
        input:
            bams = CrossLocus.final_bam,
            prune_pg_header = prune_pg_header_merge_final_bams,
            count_reads = true,
            output_name = sample_name + ".CUDLL.bam"
    }

    # Supplementary BAMs: non-mito sorted by construction; mito branch sorts explicitly before merge.
    if (emit_supplementary_alignments) {
        Array[File] supplementary_bams_filtered = flatten([
            select_all(LocalOverlapNonMito.supplementary_alignments_bam),
            select_all(LocalOverlapMito.supplementary_alignments_bam)
        ])
        if (length(supplementary_bams_filtered) > 0) {
            call MergeFinalBams as MergeSupplementaryBams {
                input:
                    bams = supplementary_bams_filtered,
                    prune_pg_header = prune_pg_header_merge_final_bams,
                    output_name = sample_name + ".supplementary_alignments.merged.bam"
            }
        }
    }

    output {
        File   CUDLL_bam                       = MergeFinalBams.merged_bam
        File   CUDLL_bai                       = MergeFinalBams.merged_bai
        # Raw reads behind the molecules (sum of DC); CUDLL_total_reads below = molecules
        Float  CUDLL_total_raw_reads           = read_float(select_first([MergeFinalBams.raw_read_count_txt])) # Float: sums pass 2^31 (Cromwell Int is 32-bit)
        File?  CUDLL_supplementary_bam         = MergeSupplementaryBams.merged_bam
        File?  CUDLL_supplementary_bai         = MergeSupplementaryBams.merged_bai
        Array[File]  CUDLL_pass2_shards_bam    = CrossLocus.final_bam
        Array[File]  CUDLL_pass2_shards_bai    = CrossLocus.final_bai
        Array[File?] CUDLL_pass1_only_bam      = MergeShardConsensusSortedBams.merged_bam
        Array[File?] CUDLL_pass1_only_bai      = MergeShardConsensusSortedBams.merged_bai
        # One per shard, in the order of input_bams; empty unless emit_fusion_umi_tables.
        Array[File]  CUDLL_fusion_umi_tables   = select_all(CrossLocus.fusion_umi_table)
        Int    CUDLL_total_reads               = read_int(select_first([MergeFinalBams.read_count_txt]))
        File?  CUDLL_calibration               = calibration
    }
}

task CreateIndex {
    input {
        File input_bam
        String docker_image
    }

    Int disk_gb = ceil(size(input_bam, "GB")) + 10

    command <<<
        set -euo pipefail
        samtools index -@ 2 -o "~{basename(input_bam)}.bai" "~{input_bam}"
    >>>

    output {
        File bam_index = basename(input_bam) + ".bai"
    }

    runtime {
        cpu: 2
        memory: "2 GB"
        docker: docker_image
        disks: "local-disk ~{disk_gb} SSD"
        predefinedMachineType: "n2d-highcpu-2"
        preemptible: 3
    }
}

task Calibrate {
    # Bare pass-1 run (first UMI stage of the preset, no consensus, no records) over every contig but the mitochondrial one; writes the
    # calibration file of the posterior stage for all shards of the run (cudll_local_overlap --calib-out).
    input {
        File input_bam
        File input_bai
        String preset
        String barcode_tag
        String umi_tag
        String mitochondrial_contig_name = "chrM"
        File? calibration_cells
        Int? calibration_min_umis
        File? calibration_loci

        Int? cpu
        Int? memory_gb

        String docker_image
    }

    # Measured on c3d (2026-12-03): a 3' group of 254 M raw reads takes ~5 min on 4 vCPU with 9.4 GB; a 5' group of 292 M raw reads with
    # immunoglobulin-rich cells needed 40.5 GB (reads waiting for the workers): the default fits 3' groups; for raw 5' groups with such cells
    # set calibration_memory_gb = 64 (c3d-highmem-8) until precollapsed input is sized.
    Int task_cpu = select_first([cpu, 4])
    Int task_memory_gb = select_first([memory_gb, 32])
    # C3D has no custom shape; round up to the nearest fixed tier (4/8/16/30/60/90/180/360).
    Int cpu_tier = if task_cpu <= 4 then 4
        else if task_cpu <= 8 then 8
        else if task_cpu <= 16 then 16
        else if task_cpu <= 30 then 30
        else if task_cpu <= 60 then 60
        else if task_cpu <= 90 then 90
        else if task_cpu <= 180 then 180
        else 360
    Int mem_tier = if task_memory_gb <= 32 then 4
        else if task_memory_gb <= 64 then 8
        else if task_memory_gb <= 128 then 16
        else if task_memory_gb <= 240 then 30
        else if task_memory_gb <= 480 then 60
        else if task_memory_gb <= 720 then 90
        else if task_memory_gb <= 1440 then 180
        else 360
    Int effective_cpu = if cpu_tier >= mem_tier then cpu_tier else mem_tier
    # c3d-highcpu RAM is non-uniform per tier; use exact values.
    Int highcpu_ram = if effective_cpu == 4 then 8
        else if effective_cpu == 8 then 16
        else if effective_cpu == 16 then 32
        else if effective_cpu == 30 then 59
        else if effective_cpu == 60 then 118
        else if effective_cpu == 90 then 177
        else if effective_cpu == 180 then 354
        else 708
    String machine_type = if task_memory_gb <= highcpu_ram
        then "c3d-highcpu-${effective_cpu}"
        else if task_memory_gb <= effective_cpu * 4
        then "c3d-standard-${effective_cpu}"
        else "c3d-highmem-${effective_cpu}"

    String min_umis_arg = if defined(calibration_min_umis) then "--calib-min-umis " + select_first([calibration_min_umis]) else ""
    Int disk_gb = ceil(size(input_bam, "GB")) + 20

    command <<<
        set -euo pipefail

        mv "~{input_bam}" "~{basename(input_bam)}"
        mv "~{input_bai}" "~{basename(input_bam)}.bai"

        chrom_list=$(samtools view -H "~{basename(input_bam)}" | awk -v mito="~{mitochondrial_contig_name}" '
            $1 == "@SQ" {
                for (i = 2; i <= NF; ++i) {
                    if ($i ~ /^SN:/) {
                        contig = substr($i, 4)
                        if (contig != mito) { out = (out == "" ? contig : out " " contig) }
                        break
                    }
                }
            }
            END { print out }
        ')

        cudll_local_overlap \
            -i "~{basename(input_bam)}" \
            -o calibration_bare_run.bam \
            -t ~{effective_cpu} \
            -c "${chrom_list}" \
            --barcode ~{barcode_tag} \
            --umi ~{umi_tag} \
            -x ~{preset} \
            ~{if defined(calibration_cells) then "--calib-cells \"" + select_first([calibration_cells]) + "\"" else ""} \
            ~{min_umis_arg} \
            ~{if defined(calibration_loci) then "--calib-loci \"" + select_first([calibration_loci]) + "\"" else ""} \
            --calib-out calibration.txt
        rm -f calibration_bare_run.bam
    >>>

    output {
        File calibration_file = "calibration.txt"
    }

    # GCP Batch rejects predefinedMachineType + explicit cpu/memory together; omit them.
    runtime {
        docker: docker_image
        disks: "local-disk ~{disk_gb} SSD"
        predefinedMachineType: "~{machine_type}"
        preemptible: 3
    }
}

task LocalOverlap {
    input {
        File input_bam
        File input_bai
        File? reference_fasta
        File? reference_fai

        String output_prefix
        String barcode_tag
        String umi_tag
        String preset
        String? tags
        Boolean no_consensus
        Boolean emit_supplementary_alignments
        Boolean emit_consensus_sorted
        Boolean mitochondrial_only = false
        String mitochondrial_contig_name = "chrM"
        Boolean no_umi_posterior = false
        File? calibration
        String? extra_args

        Int? cpu
        Int? memory_gb

        String docker_image
    }

    Int task_cpu = select_first([cpu, 8])
    Int task_memory_gb = select_first([memory_gb, 32])
    # C3D has no custom shape; round up to the nearest fixed tier (4/8/16/30/60/90/180/360).
    Int cpu_tier = if task_cpu <= 4 then 4
        else if task_cpu <= 8 then 8
        else if task_cpu <= 16 then 16
        else if task_cpu <= 30 then 30
        else if task_cpu <= 60 then 60
        else if task_cpu <= 90 then 90
        else if task_cpu <= 180 then 180
        else 360
    Int mem_tier = if task_memory_gb <= 32 then 4
        else if task_memory_gb <= 64 then 8
        else if task_memory_gb <= 128 then 16
        else if task_memory_gb <= 240 then 30
        else if task_memory_gb <= 480 then 60
        else if task_memory_gb <= 720 then 90
        else if task_memory_gb <= 1440 then 180
        else 360
    Int effective_cpu = if cpu_tier >= mem_tier then cpu_tier else mem_tier
    # c3d-highcpu RAM is non-uniform per tier; use exact values.
    Int highcpu_ram = if effective_cpu == 4 then 8
        else if effective_cpu == 8 then 16
        else if effective_cpu == 16 then 32
        else if effective_cpu == 30 then 59
        else if effective_cpu == 60 then 118
        else if effective_cpu == 90 then 177
        else if effective_cpu == 180 then 354
        else 708
    String machine_type = if task_memory_gb <= highcpu_ram
        then "c3d-highcpu-${effective_cpu}"
        else if task_memory_gb <= effective_cpu * 4
        then "c3d-standard-${effective_cpu}"
        else "c3d-highmem-${effective_cpu}"

    String tags_arg = if defined(tags) then "--tags " + tags else ""
    String supplementary_alignments_bam_path = output_prefix + ".supplementary_alignments.bam"
    String supplementary_alignments_arg = if emit_supplementary_alignments then "--sa-read-bam " + supplementary_alignments_bam_path else ""
    # The preset sets the priming and the UMI rule; extra_args come after it and take precedence.
    String mode_args = "-x " + preset + (if no_umi_posterior then " --no-umi-posterior" else "")
    String extra_arg = select_first([extra_args, ""])
    # Peak is the CB-sort merge: input + temp shards (level 1, CB-scattered, ~1.8x input observed) + output (>= input).
    Int disk_gb = ceil(size(input_bam, "GB") * 5) + 20

    command <<<
        set -euo pipefail

        mv "~{input_bam}" "~{basename(input_bam)}"
        mv "~{input_bai}" "~{basename(input_bam)}.bai"

        set +e
        _input_dev=$(df --output=source "$(dirname "$(readlink -f "~{basename(input_bam)}")")" 2>/dev/null | tail -n1)
        _base_dev=$(lsblk -no PKNAME "$_input_dev" 2>/dev/null | head -n1)
        if [ -n "$_base_dev" ] && [ -w "/sys/block/$_base_dev/queue/read_ahead_kb" ]; then
            echo 4096 > "/sys/block/$_base_dev/queue/read_ahead_kb"
            echo "[info] set read_ahead_kb=4096 on $_base_dev"
        else
            echo "[info] read_ahead tune skipped (base_dev='$_base_dev', input_dev='$_input_dev')"
        fi
        set -e

        chrom_list=$(samtools view -H "~{basename(input_bam)}" | awk -v mito="~{mitochondrial_contig_name}" -v mito_only="~{if mitochondrial_only then "1" else "0"}" '
            $1 == "@SQ" {
                contig = ""
                for (i = 2; i <= NF; ++i) {
                    if ($i ~ /^SN:/) {
                        contig = substr($i, 4)
                        break
                    }
                }
                if (contig == "") {
                    next
                }
                if ((mito_only == 1 && contig == mito) || (mito_only == 0 && contig != mito)) {
                    if (out != "") {
                        out = out " "
                    }
                    out = out contig
                }
            }
            END {
                print out
            }
        ')

        if [ "~{mitochondrial_only}" = "true" ]; then
            # --cb-sorted-input bounds memory by per-CB depth (every preset fixes the priming, so no priming=auto path).
            samtools view -h --no-PG -u -@ 1 "~{basename(input_bam)}" "${chrom_list}" | \
                samtools sort --no-PG -u -@ 4 -t ~{barcode_tag} | \
                cudll_local_overlap \
                    -i - \
                    -o - \
                    ~{if defined(reference_fasta) then "-r \"" + select_first([reference_fasta]) + "\"" else ""} \
                    ~{tags_arg} \
                    ~{supplementary_alignments_arg} \
                    ~{if no_consensus then "--no-consensus" else ""} \
                    -t ~{effective_cpu} \
                    --barcode ~{barcode_tag} \
                    --umi ~{umi_tag} \
                    ~{mode_args} \
                    ~{if defined(calibration) then "--calib \"" + select_first([calibration]) + "\"" else ""} \
                    ~{extra_arg} \
                    --cb-sorted-input | \
                samtools sort --no-PG -@ 4 -t ~{barcode_tag} \
                -o "~{output_prefix}.consensus.bam" -
        else
            cudll_local_overlap \
                -i "~{basename(input_bam)}" \
                -o - \
                ~{if defined(reference_fasta) then "-r \"" + select_first([reference_fasta]) + "\"" else ""} \
                ~{tags_arg} \
                ~{supplementary_alignments_arg} \
                ~{if no_consensus then "--no-consensus" else ""} \
                -t ~{effective_cpu} \
                -c "${chrom_list}" \
                --barcode ~{barcode_tag} \
                --umi ~{umi_tag} \
                ~{mode_args} \
                ~{if defined(calibration) then "--calib \"" + select_first([calibration]) + "\"" else ""} \
                ~{extra_arg} | \
                samtools sort --no-PG -@ 4 -t ~{barcode_tag} \
                -o "~{output_prefix}.consensus.bam" -
        fi

        if [ "~{emit_supplementary_alignments}" = "true" ] && [ "~{mitochondrial_only}" = "true" ]; then
            samtools sort --no-PG -@ 4 \
            -o "~{output_prefix}.supplementary_alignments.sorted.bam" \
            "~{supplementary_alignments_bam_path}"
            mv "~{output_prefix}.supplementary_alignments.sorted.bam" "~{supplementary_alignments_bam_path}"
        fi

        if [ "~{emit_consensus_sorted}" = "true" ]; then
            # Input is no longer needed; free it before the second sort.
            rm -f "~{basename(input_bam)}" "~{basename(input_bam)}.bai"

            samtools sort --no-PG --write-index -@ 4 \
            -o "~{output_prefix}.consensus.sorted.bam##idx##~{output_prefix}.consensus.sorted.bam.bai" \
            "~{output_prefix}.consensus.bam"
        fi
    >>>

    output {
        File consensus_bam = "~{output_prefix}.consensus.bam"
        File? supplementary_alignments_bam = supplementary_alignments_bam_path
        File? consensus_sorted_bam = "~{output_prefix}.consensus.sorted.bam"
        File? consensus_sorted_bai = "~{output_prefix}.consensus.sorted.bam.bai"
    }

    # GCP Batch rejects predefinedMachineType + explicit cpu/memory together; omit them.
    runtime {
        docker: docker_image
        disks: "local-disk ~{disk_gb} SSD"
        predefinedMachineType: "~{machine_type}"
        preemptible: 3
    }
}

task MergeTagSortedBams {
    input {
        Array[File] bams
        String sort_tag
        Boolean prune_pg_header = false
        String output_name
    }

    Int diskGB = ceil(size(bams, "GB") * (if prune_pg_header then 3.5 else 2.5) + 20)

    command <<<
        set -euo pipefail

        prune_pg_header() {
            local input_bam="$1"
            local output_bam="$2"
            local header_sam="$3"

            samtools view -H "${input_bam}" | awk '
                !/^@PG\t/ { print; next }
                /\tPN:minimap2(\t|$)/ { print; next }
                /\tPN:cudll_local_overlap(\t|$)/ {
                    if (local_line == "") {
                        local_line = $0
                        sub(/\tPP:[^\t]+/, "", local_line)
                    }
                    next
                }
                /\tPN:cudll_cross_locus(\t|$)/ {
                    if (cross_line == "") {
                        cross_line = $0
                        sub(/\tPP:[^\t]+/, "", cross_line)
                        sub(/\tPN:cudll_cross_locus/, "\tPN:cudll_cross_locus\tPP:cudll_local_overlap", cross_line)
                    }
                    next
                }
                { next }
                END {
                    if (local_line != "") print local_line
                    if (cross_line != "") print cross_line
                }
            ' > "${header_sam}"

            samtools reheader -P "${header_sam}" "${input_bam}" > "${output_bam}"
        }

        if [ "~{prune_pg_header}" = "true" ]; then
            declare -a merge_inputs=()

            for bam in ~{sep=' ' bams}; do
                pruned_bam="pruned_$(basename "$bam")"
                header_sam="${pruned_bam%.bam}.header.sam"

                prune_pg_header "$bam" "$pruned_bam" "$header_sam"
                merge_inputs+=("${pruned_bam}")
                rm -f "${header_sam}"
            done

            samtools merge --no-PG -@ 2 -t "~{sort_tag}" -o "~{output_name}" "${merge_inputs[@]}"
        else
            samtools merge --no-PG -@ 2 -t "~{sort_tag}" -o "~{output_name}" ~{sep=' ' bams}
        fi
    >>>

    output {
        File output_bam = "~{output_name}"
    }

    runtime {
        docker: "us-central1-docker.pkg.dev/methods-dev-lab/samtools/samtools:latest"
        cpu: 2
        memory: "2 GB"
        disks: "local-disk ~{diskGB} SSD"
        preemptible: 2
        predefinedMachineType: "n2d-highcpu-2"
    }
}

task CrossLocus {
    input {
        File consensus_bam
        String output_prefix
        String barcode_tag
        String umi_tag
        Float identity
        Boolean umi_allow_indel = false
        Boolean emit_fusion_umi_table = false
        String? extra_args

        Int? cpu
        Int? memory_gb

        String docker_image
    }

    Int task_cpu = select_first([cpu, 16])
    Int task_memory_gb = select_first([memory_gb, 16])
    # C3D has no custom shape; round up to the nearest fixed tier (4/8/16/30/60/90/180/360).
    Int cpu_tier = if task_cpu <= 4 then 4
        else if task_cpu <= 8 then 8
        else if task_cpu <= 16 then 16
        else if task_cpu <= 30 then 30
        else if task_cpu <= 60 then 60
        else if task_cpu <= 90 then 90
        else if task_cpu <= 180 then 180
        else 360
    Int mem_tier = if task_memory_gb <= 32 then 4
        else if task_memory_gb <= 64 then 8
        else if task_memory_gb <= 128 then 16
        else if task_memory_gb <= 240 then 30
        else if task_memory_gb <= 480 then 60
        else if task_memory_gb <= 720 then 90
        else if task_memory_gb <= 1440 then 180
        else 360
    Int effective_cpu = if cpu_tier >= mem_tier then cpu_tier else mem_tier
    # c3d-highcpu RAM is non-uniform per tier; use exact values.
    Int highcpu_ram = if effective_cpu == 4 then 8
        else if effective_cpu == 8 then 16
        else if effective_cpu == 16 then 32
        else if effective_cpu == 30 then 59
        else if effective_cpu == 60 then 118
        else if effective_cpu == 90 then 177
        else if effective_cpu == 180 then 354
        else 708
    String machine_type = if task_memory_gb <= highcpu_ram
        then "c3d-highcpu-${effective_cpu}"
        else if task_memory_gb <= effective_cpu * 4
        then "c3d-standard-${effective_cpu}"
        else "c3d-highmem-${effective_cpu}"

    String umi_flag = if umi_allow_indel then "--umi-allow-indel" else "--umi-hamming-only"
    String fusion_umi_table_path = output_prefix + ".fusion_umis.tsv.gz"
    String fusion_umi_table_arg = if emit_fusion_umi_table then "--fusion-umi-table " + fusion_umi_table_path else ""
    Int disk_gb = ceil(size(consensus_bam, "GB") * 4) + 20

    command <<<
        set -euo pipefail

        # --min-ud-support 1 --no-alias-support-ratio --overlap-guard: the decided pass-2 set (the defaults of cudll_cross_locus from
        # 2026-12-03; given explicitly so older images behave the same).
        cudll_cross_locus \
            -i "~{consensus_bam}" \
            -o - \
            -t ~{effective_cpu} \
            --barcode ~{barcode_tag} \
            --umi ~{umi_tag} \
            --identity ~{identity} \
            ~{umi_flag} \
            ~{fusion_umi_table_arg} \
            --min-ud-support 1 \
            --no-alias-support-ratio \
            --overlap-guard \
            --rank-by-aligned-bases \
            ~{select_first([extra_args, ""])} | \
            samtools sort --no-PG --write-index -@ 4 \
            -o "~{output_prefix}.consensus.homology_dedup.sorted.bam##idx##~{output_prefix}.consensus.homology_dedup.sorted.bam.bai" \
            -
    >>>

    output {
        File final_bam = "~{output_prefix}.consensus.homology_dedup.sorted.bam"
        File final_bai = "~{output_prefix}.consensus.homology_dedup.sorted.bam.bai"
        File? fusion_umi_table = fusion_umi_table_path
    }

    # GCP Batch rejects predefinedMachineType + explicit cpu/memory together; omit them.
    runtime {
        docker: docker_image
        disks: "local-disk ~{disk_gb} SSD"
        predefinedMachineType: "~{machine_type}"
        preemptible: 3
    }
}

task MergeFinalBams {
    input {
        Array[File] bams
        Boolean prune_pg_header = false
        Boolean count_reads = false
        String output_name
    }

    Int diskGB = ceil(size(bams, "GB") * (if prune_pg_header then 3.5 else 2.5) + 20)

    command <<<
        set -euo pipefail

        prune_pg_header() {
            local input_bam="$1"
            local output_bam="$2"
            local header_sam="$3"

            samtools view -H "${input_bam}" | awk '
                !/^@PG\t/ { print; next }
                /\tPN:minimap2(\t|$)/ { print; next }
                /\tPN:cudll_local_overlap(\t|$)/ {
                    if (local_line == "") {
                        local_line = $0
                        sub(/\tPP:[^\t]+/, "", local_line)
                    }
                    next
                }
                /\tPN:cudll_cross_locus(\t|$)/ {
                    if (cross_line == "") {
                        cross_line = $0
                        sub(/\tPP:[^\t]+/, "", cross_line)
                        sub(/\tPN:cudll_cross_locus/, "\tPN:cudll_cross_locus\tPP:cudll_local_overlap", cross_line)
                    }
                    next
                }
                { next }
                END {
                    if (local_line != "") print local_line
                    if (cross_line != "") print cross_line
                }
            ' > "${header_sam}"

            samtools reheader -P "${header_sam}" "${input_bam}" > "${output_bam}"
        }

        if [ "~{prune_pg_header}" = "true" ]; then
            declare -a merge_inputs=()

            for bam in ~{sep=' ' bams}; do
                pruned_bam="pruned_$(basename "$bam")"
                header_sam="${pruned_bam%.bam}.header.sam"

                prune_pg_header "$bam" "$pruned_bam" "$header_sam"
                merge_inputs+=("${pruned_bam}")
                rm -f "${header_sam}"
            done

            samtools merge --no-PG --write-index -p -@ 4 -o ~{output_name}##idx##~{output_name}.bai "${merge_inputs[@]}"
        else
            samtools merge --no-PG --write-index -p -@ 4 -o ~{output_name}##idx##~{output_name}.bai ~{sep=' ' bams}
        fi

        if [ "~{count_reads}" = "true" ]; then
            # Molecules: the final BAM also has records for supplementary pieces of chimeras (DC = DS); count the others.
            # Raw reads: sum of DC - DS over all records (DS = part of DC that entered through supplementary alignments, so a split
            # read counts once; DC 1 when absent).
            samtools view -@ 4 --keep-tag DC,DS -F 0x904 "~{output_name}" \
                | awk -F'\t' '{d=1; e=0; for(i=12;i<=NF;i++){t=substr($i,1,5); if(t=="DC:i:") d=substr($i,6)+0; else if(t=="DS:i:") e=substr($i,6)+0} if(!e || d>e) n++; s+=d-e} END{print n+0 > "read_count.txt"; print s+0 > "raw_read_count.txt"}'
        fi
    >>>

    output {
        File merged_bam = "~{output_name}"
        File merged_bai = "~{output_name}.bai"
        File? read_count_txt = "read_count.txt"
        File? raw_read_count_txt = "raw_read_count.txt"
    }

    runtime {
        docker: "us-central1-docker.pkg.dev/methods-dev-lab/samtools/samtools:latest"
        disks: "local-disk ~{diskGB} SSD"
        preemptible: 2
        predefinedMachineType: "c3d-highcpu-4"
    }
}
