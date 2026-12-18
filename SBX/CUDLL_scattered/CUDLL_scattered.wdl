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
        # Reads with supplementary alignments, for fusion callers (CTAT-LR-fusion: samtools fastq -F 0x900):
        # - non_deduplicated_supplementary: the INPUT reads with an SA tag or 0x800, as they come (pass 1 --sa-read-bam), every copy of
        #   every read of a chimeric molecule;
        # - deduplicated_corrected_supplementary: the FINISHED records with an SA tag or 0x800 after CUDLL's dedup and chimera resolution
        #   (pass 2 --sa-read-bam, CUDLL >= 0.13.0): one record per molecule (linked pieces as a split alignment, the 0x800 pieces hard-
        #   clipped), artefact and fold-back SA removed. Off by default (older images do not have the pass-2 option).
        Boolean emit_non_deduplicated_supplementary = true
        Boolean emit_deduplicated_corrected_supplementary = false
        # Per group, in the order of input_bams: the pass-1 BAM (non-mito + mito, coordinate-sorted, indexed; CUDLL_pass1_only_bam) and the
        # pass-2 BAM (indexed; CUDLL_pass2_shards_bam). Off by default: the merged BAM holds the pass-2 records of every group.
        Boolean emit_consensus_sorted = false
        Boolean emit_group_bams = false
        # One gzip table per group of the UMIs of each chimeric molecule (cudll_cross_locus --fusion-umi-table), for the fusion regroup workflow.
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

        # input_bams = cell-barcode-disjoint groups (e.g. the aligned PreAlignmentCollapse groups). One task runs passes 1 and 2 of up to
        # groups_per_task groups (the groups are spread evenly over ceil(groups / groups_per_task) tasks), parallel_groups at a time with
        # threads_per_group threads each, and merges them; a final merge joins the tasks' BAMs when there are several.
        Int groups_per_task = 48
        Int? parallel_groups           # default: the task's vCPUs / threads_per_group
        Int threads_per_group = 4
        Int? cpu                       # vCPUs of a group task (default 16)
        Int? memory_gb                 # RAM of a group task (default 32 GB: c3d-highcpu-16)

        String docker_image_cudll
    }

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

    # Groups in tasks: ceil(groups / groups_per_task) tasks, the groups spread evenly over them, in input order (task 1 = the first groups).
    Int n_groups = length(input_bams)
    Int n_tasks = (n_groups + groups_per_task - 1) / groups_per_task
    Int groups_in_task = (n_groups + n_tasks - 1) / n_tasks
    # Not optional: Cromwell cannot look up an unset optional input inside the scatter below. Empty = the group task indexes the BAMs.
    Array[File] given_bais = if need_index then [] else select_first([input_bais])

    scatter (task_idx in range(n_tasks)) {
        scatter (j in range(groups_in_task)) {
            Int group_idx = task_idx * groups_in_task + j
            if (group_idx < n_groups) {
                File member_bam = input_bams[group_idx]
            }
            if (group_idx < n_groups && !need_index) {
                File member_bai = given_bais[group_idx]
            }
        }

        call CudllGroups {
            input:
                input_bams = select_all(member_bam),
                input_bais = select_all(member_bai),
                reference_fasta = reference_fasta,
                reference_fai = reference_fai,
                output_prefix = if n_tasks == 1 then sample_name else "~{sample_name}.task~{task_idx + 1}",
                barcode_tag = barcode_tag,
                umi_tag = umi_tag,
                tags = tags,
                no_consensus = no_consensus,
                preset = preset,
                no_umi_posterior = no_calibration,
                calibration = calibration,
                local_overlap_extra_args = local_overlap_extra_args,
                identity = identity,
                umi_allow_indel = cross_locus_umi_allow_indel,
                emit_fusion_umi_table = emit_fusion_umi_tables,
                cross_locus_extra_args = cross_locus_extra_args,
                emit_non_deduplicated_supplementary = emit_non_deduplicated_supplementary,
                emit_deduplicated_corrected_supplementary = emit_deduplicated_corrected_supplementary,
                emit_consensus_sorted = emit_consensus_sorted,
                emit_group_bams = emit_group_bams,
                prune_pg_header = prune_pg_header_merge_final_bams,
                mitochondrial_contig_name = mitochondrial_contig_name,
                parallel_groups = parallel_groups,
                threads_per_group = threads_per_group,
                cpu = cpu,
                memory_gb = memory_gb,
                docker_image = docker_image_cudll
        }
    }

    # Several tasks: one merge of their BAMs (coordinate order) and one of each kind of supplementary BAM; the counts are the tasks' sums.
    if (n_tasks > 1) {
        call MergeFinalBams {
            input:
                bams = CudllGroups.merged_bam,
                prune_pg_header = prune_pg_header_merge_final_bams,
                read_count_files = CudllGroups.read_count_txt,
                raw_read_count_files = CudllGroups.raw_read_count_txt,
                output_name = sample_name + ".CUDLL.bam"
        }
        if (emit_non_deduplicated_supplementary) {
            call MergeFinalBams as MergeNonDedupSupplementaryBams {
                input:
                    bams = select_all(CudllGroups.non_deduplicated_supplementary_bam),
                    prune_pg_header = prune_pg_header_merge_final_bams,
                    output_name = sample_name + ".non_deduplicated_supplementary.bam"
            }
        }
        if (emit_deduplicated_corrected_supplementary) {
            call MergeFinalBams as MergeDedupCorrectedSupplementaryBams {
                input:
                    bams = select_all(CudllGroups.deduplicated_corrected_supplementary_bam),
                    prune_pg_header = prune_pg_header_merge_final_bams,
                    output_name = sample_name + ".deduplicated_corrected_supplementary.bam"
            }
        }
    }

    output {
        File   CUDLL_bam                       = select_first([MergeFinalBams.merged_bam, CudllGroups.merged_bam[0]])
        File   CUDLL_bai                       = select_first([MergeFinalBams.merged_bai, CudllGroups.merged_bai[0]])
        # Raw reads behind the molecules (sum of DC - DS); CUDLL_total_reads below = molecules
        Float  CUDLL_total_raw_reads           = read_float(select_first([MergeFinalBams.raw_read_count_txt, CudllGroups.raw_read_count_txt[0]])) # Float: sums pass 2^31 (Cromwell Int is 32-bit)
        File?  CUDLL_non_deduplicated_supplementary_bam          = if n_tasks > 1 then MergeNonDedupSupplementaryBams.merged_bam else CudllGroups.non_deduplicated_supplementary_bam[0]
        File?  CUDLL_non_deduplicated_supplementary_bai          = if n_tasks > 1 then MergeNonDedupSupplementaryBams.merged_bai else CudllGroups.non_deduplicated_supplementary_bai[0]
        File?  CUDLL_deduplicated_corrected_supplementary_bam    = if n_tasks > 1 then MergeDedupCorrectedSupplementaryBams.merged_bam else CudllGroups.deduplicated_corrected_supplementary_bam[0]
        File?  CUDLL_deduplicated_corrected_supplementary_bai    = if n_tasks > 1 then MergeDedupCorrectedSupplementaryBams.merged_bai else CudllGroups.deduplicated_corrected_supplementary_bai[0]
        # Per group, in the order of input_bams: pass-2 BAMs (emit_group_bams), pass-1 BAMs (emit_consensus_sorted), fusion UMI tables
        # (emit_fusion_umi_tables); empty when off.
        Array[File]  CUDLL_pass2_shards_bam    = flatten(CudllGroups.group_bams)
        Array[File]  CUDLL_pass2_shards_bai    = flatten(CudllGroups.group_bais)
        Array[File]  CUDLL_pass1_only_bam      = flatten(CudllGroups.pass1_bams)
        Array[File]  CUDLL_pass1_only_bai      = flatten(CudllGroups.pass1_bais)
        Array[File]  CUDLL_fusion_umi_tables   = flatten(CudllGroups.fusion_umi_tables)
        Float  CUDLL_total_reads               = read_float(select_first([MergeFinalBams.read_count_txt, CudllGroups.read_count_txt[0]])) # Float: molecules can pass 2^31 too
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
    # calibration file of the posterior stage for all groups of the run (cudll_local_overlap --calib-out).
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

# Pass 1 (non-mito, mito) and pass 2 of several cell-barcode-disjoint groups in one VM, parallel_groups groups at a time. Per group, as in
# the former per-group tasks: pass 1 non-mito | sort -t CB; chrM | sort -t CB | pass 1 --cb-sorted-input | sort -t CB; merge -t CB of
# the two | pass 2 | sort. A barcode may not come back in the pass-2 input, so the two pass-1 outputs are merged per group, never across
# groups. Then one merge of the groups' pass-2 BAMs and one of their supplementary BAMs; the read counts are summed over the groups
# (groups share no barcode, so the sums equal a count over the merged BAM).
task CudllGroups {
    input {
        Array[File] input_bams
        Array[File] input_bais         # empty: indexed here
        File? reference_fasta
        File? reference_fai
        String output_prefix

        String barcode_tag
        String umi_tag
        String preset
        String? tags
        Boolean no_consensus
        Boolean no_umi_posterior = false
        File? calibration
        String? local_overlap_extra_args
        Float identity
        Boolean umi_allow_indel = false
        Boolean emit_fusion_umi_table = false
        String? cross_locus_extra_args
        Boolean emit_non_deduplicated_supplementary
        Boolean emit_deduplicated_corrected_supplementary = false
        Boolean emit_consensus_sorted
        Boolean emit_group_bams = false
        Boolean prune_pg_header = false
        String mitochondrial_contig_name = "chrM"

        Int? parallel_groups
        Int threads_per_group = 4
        Int? cpu
        Int? memory_gb

        String docker_image
    }

    Int task_cpu = select_first([cpu, 16])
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
    # Measured 2026-12-04 (PBMC 5' groups of ~5 M records, 16 vCPU): 4 groups at once with 4 threads each ~28 s per group, peak ~8.4 GB
    # in all; a single group's chain peaks at 2-5 GB (pass 2 of the deepest cells).
    Int n_parallel = select_first([parallel_groups, if effective_cpu / threads_per_group > 0 then effective_cpu / threads_per_group else 1])

    # The preset sets the priming and the UMI rule; extra args come after it and take precedence.
    # File arguments (-r, --calib) are added in the command: in a String declaration Cromwell gives a File its gs:// path.
    String pass1_args = (if defined(tags) then " --tags " + select_first([tags]) else "")
        + (if no_consensus then " --no-consensus" else "")
        + " --barcode " + barcode_tag + " --umi " + umi_tag + " -x " + preset + (if no_umi_posterior then " --no-umi-posterior" else "")
    # --min-ud-support 1 --no-alias-support-ratio --overlap-guard: the decided pass-2 set (the defaults of cudll_cross_locus from
    # 2026-12-03; given explicitly so older images behave the same).
    String pass2_args = "--barcode " + barcode_tag + " --umi " + umi_tag
        + (if umi_allow_indel then " --umi-allow-indel" else " --umi-hamming-only")
        + " --min-ud-support 1 --no-alias-support-ratio --overlap-guard --rank-by-aligned-bases"
    # Inputs + per-group outputs (pass-2 BAM ~0.3x, supplementary ~0.15x, temporaries of the groups in flight) + the merged BAMs + reference.
    Int disk_gb = ceil(size(input_bams, "GB") * 2.5 + size(reference_fasta, "GB")) + 30

    command <<<
        set -euo pipefail

        # Group g of the list -> gNNNNN.in.bam (+ .bai); groups.idx = index, name (input BAM without .bam), in input order.
        # gs:// inputs are not localized by Cromwell (one file at a time, ~21 MB/s: ~33 min for 47 groups): copied here 16 at a time with
        # samtools cat (BGZF blocks as they are; htslib GCS, token from the metadata server via bash) and indexed in run_group.
        token() {
            exec 3<> /dev/tcp/metadata.google.internal/80
            printf 'GET /computeMetadata/v1/instance/service-accounts/default/token HTTP/1.0\r\nHost: metadata.google.internal\r\nMetadata-Flavor: Google\r\n\r\n' >&3
            sed -n 's/.*"access_token" *: *"\([^"]*\)".*/\1/p' <&3; exec 3>&-
        }
        # samtools cat ends its copy on a read error as on the end of the file: it then warns "Unexpected block structure ... Possible output
        # corruption" and exits 0 (a cut between BGZF blocks gives a valid, truncated BAM), so its messages count as a failure too.
        # Timeouts: a stalled token request or transfer is retried instead of hanging the task.
        fetch() { # $1 = gs:// path, $2 = local file
            local a tok
            for a in 1 2 3 4 5; do
                tok=$(timeout 30 bash -c token) || tok=""
                if GCS_OAUTH_TOKEN=$tok timeout 3600 samtools cat --no-PG -o "$2.part" "$1" 2> "$2.err" \
                    && ! grep -qE 'Unexpected block structure|truncated|ERROR|\[E::' "$2.err"; then
                    [ ! -s "$2.err" ] || cat "$2.err" >&2
                    mv "$2.part" "$2"; rm -f "$2.err"; return 0
                fi
                echo "[fetch] retry $a: $1: $(tr '\n' ' ' < "$2.err" | cut -c1-300)" >&2; rm -f "$2.part"; sleep $((a * 10))
            done
            echo "FATAL: cannot fetch $1" >&2; return 1
        }
        export -f token fetch
        i=0; : > fetch.tsv
        while IFS= read -r b; do
            i=$((i + 1)); g=$(printf 'g%05d' "$i")
            if [[ "$b" == gs://* ]]; then printf '%s\t%s\n' "$b" "$g.in.bam" >> fetch.tsv; else ln -s "$b" "$g.in.bam"; fi
            printf '%s\t%s\n' "$i" "$(basename "$b" .bam)" >> groups.idx
        done < ~{write_lines(input_bams)}
        if [ -s fetch.tsv ]; then
            s=$SECONDS
            xargs -a fetch.tsv -P 16 -d '\n' -I{} bash -c 'IFS=$'"'"'\t'"'"' read -r u f <<< "$1"; fetch "$u" "$f"' _ {}
            echo "[fetch] $(wc -l < fetch.tsv) BAMs, $(du -cshL g?????.in.bam | tail -n1 | cut -f1) in $((SECONDS - s)) s"
        fi
        i=0
        while IFS= read -r x; do # local indexes only (gs:// ones are rebuilt by run_group)
            i=$((i + 1)); [[ "$x" == gs://* ]] || ln -s "$x" "$(printf 'g%05d' "$i").in.bam.bai"
        done < ~{write_lines(input_bais)}
        echo "[groups] $(wc -l < groups.idx) groups, ~{n_parallel} at a time, ~{threads_per_group} threads each, machine ~{machine_type}"

        set +e
        _input_dev=$(df --output=source "$(dirname "$(readlink -f g00001.in.bam)")" 2>/dev/null | tail -n1)
        _base_dev=$(lsblk -no PKNAME "$_input_dev" 2>/dev/null | head -n1)
        if [ -n "$_base_dev" ] && [ -w "/sys/block/$_base_dev/queue/read_ahead_kb" ]; then
            echo 4096 > "/sys/block/$_base_dev/queue/read_ahead_kb"
            echo "[info] set read_ahead_kb=4096 on $_base_dev"
        else
            echo "[info] read_ahead tune skipped (base_dev='$_base_dev', input_dev='$_input_dev')"
        fi
        set -e

        export BC="~{barcode_tag}" MITO="~{mitochondrial_contig_name}" T="~{threads_per_group}"
        export P1_ARGS="~{'-r ' + reference_fasta} ~{pass1_args} ~{'--calib ' + calibration}" P1_EXTRA="~{select_first([local_overlap_extra_args, ''])}"
        export P2_ARGS="~{pass2_args} --identity ~{identity}" P2_EXTRA="~{select_first([cross_locus_extra_args, ''])}"
        export SUPP="~{emit_non_deduplicated_supplementary}" DSUPP="~{emit_deduplicated_corrected_supplementary}" FUSION="~{emit_fusion_umi_table}" PASS1_OUT="~{emit_consensus_sorted}" GROUP_OUT="~{emit_group_bams}"

        run_group() {
            set -euo pipefail
            local i=$1 name=$2 g s nm_supp="" mi_supp="" p2_supp="" fus="" lvl="-l 1" idx="" out chroms
            g=$(printf 'g%05d' "$i"); s=$SECONDS; out="$g.final.bam"
            [ -e "$g.in.bam.bai" ] || samtools index -@ "$T" "$g.in.bam"
            if [ "$SUPP" = true ]; then nm_supp="--sa-read-bam $g.nm.supp.bam"; mi_supp="--sa-read-bam $g.mi.supp.bam"; fi
            if [ "$DSUPP" = true ]; then p2_supp="--sa-read-bam $g.p2.supp.bam"; fi   # finished records with SA / 0x800 (CUDLL >= 0.13.0)
            if [ "$FUSION" = true ]; then fus="--fusion-umi-table $g.$name.fusion_umis.tsv.gz"; fi
            if [ "$GROUP_OUT" = true ]; then lvl=""; idx="--write-index"; out="$g.final.bam##idx##$g.final.bam.bai"; fi
            chroms=$(samtools view -H "$g.in.bam" | awk -v m="$MITO" '$1 == "@SQ" { for (i = 2; i <= NF; ++i) if ($i ~ /^SN:/) { c = substr($i, 4); if (c != m) o = (o == "" ? c : o " " c); break } } END { print o }')

            cudll_local_overlap -i "$g.in.bam" -o - $P1_ARGS $nm_supp -t "$T" -c "$chroms" $P1_EXTRA 2> "$g.1_nonmito.log" \
                | samtools sort --no-PG -l 1 -@ 2 -t "$BC" -T "$g.s1" -o "$g.nm.bam" - 2>> "$g.1_nonmito.log"
            local s1=$SECONDS
            # --cb-sorted-input bounds memory by per-CB depth (every preset fixes the priming, so no priming=auto path).
            samtools view -h --no-PG -u -@ 1 "$g.in.bam" "$MITO" | samtools sort --no-PG -u -@ 2 -t "$BC" -T "$g.s2" 2> "$g.2_mito.log" \
                | cudll_local_overlap -i - -o - $P1_ARGS $mi_supp -t "$T" --cb-sorted-input $P1_EXTRA 2>> "$g.2_mito.log" \
                | samtools sort --no-PG -l 1 -@ 2 -t "$BC" -T "$g.s3" -o "$g.mi.bam" - 2>> "$g.2_mito.log"
            if [ "$SUPP" = true ]; then
                samtools sort --no-PG -l 1 -@ 2 -T "$g.s4" -o "$g.mi.supp.sorted.bam" "$g.mi.supp.bam" && mv "$g.mi.supp.sorted.bam" "$g.mi.supp.bam"
            fi
            if [ "$PASS1_OUT" = true ]; then
                samtools cat "$g.nm.bam" "$g.mi.bam" | samtools sort --no-PG -@ 2 -T "$g.s5" --write-index \
                    -o "$g.$name.consensus.sorted.bam##idx##$g.$name.consensus.sorted.bam.bai" - 2>> "$g.2_mito.log"
            fi
            local s2=$SECONDS
            samtools merge --no-PG -u -t "$BC" -o - "$g.nm.bam" "$g.mi.bam" \
                | cudll_cross_locus -i - -o - -t "$T" $P2_ARGS $p2_supp $fus $P2_EXTRA 2> "$g.3_cross_locus.log" \
                | samtools sort --no-PG $lvl -@ 2 -T "$g.s6" $idx -o "$out" - 2>> "$g.3_cross_locus.log"
            if [ "$DSUPP" = true ]; then   # written in cell order: coordinate order for the merge
                samtools sort --no-PG -l 1 -@ 2 -T "$g.s7" -o "$g.p2.supp.sorted.bam" "$g.p2.supp.bam" 2>> "$g.3_cross_locus.log" && mv "$g.p2.supp.sorted.bam" "$g.p2.supp.bam"
            fi
            rm -f "$g.nm.bam" "$g.mi.bam"
            # Molecules: records without flag 0x800 (CUDLL >= 0.13.0 flags the non-primary pieces of a linked chimeric molecule) that
            # hold primary alignments (a supplementary piece without a linked primary has DC = DS). Raw reads: sum of DC - DS over ALL
            # records, 0x800 pieces included (DS = part of DC that entered through supplementary alignments, so a split read counts once;
            # DC 1 when absent). Before 0.13.0 no record has 0x800, so the counts are those of the old -F 0x904 rule.
            samtools view --keep-tag DC,DS -F 0x104 "$g.final.bam" \
                | awk -F'\t' '{d=1; e=0; for(i=12;i<=NF;i++){t=substr($i,1,5); if(t=="DC:i:") d=substr($i,6)+0; else if(t=="DS:i:") e=substr($i,6)+0} if(int($2/2048)%2==0 && (!e || d>e)) n++; s+=d-e} END{printf "%.0f %.0f\n", n, s}' > "$g.count"
            echo "[group] $name pass1_nonmito_s=$((s1 - s)) pass1_mito_s=$((s2 - s1)) pass2_s=$((SECONDS - s2))" > "$g.time"
        }
        export -f run_group

        if ! xargs -a groups.idx -P ~{n_parallel} -d '\n' -I{} bash -c 'IFS=$'"'"'\t'"'"' read -r i n <<< "$1"; run_group "$i" "$n"' _ {}; then
            for f in g?????.*.log; do echo "== $f" >&2; tail -n 40 "$f" >&2; done
            echo "FATAL: a group failed (logs above)" >&2; exit 1
        fi
        for f in g?????.*.log; do echo "== $f" >&2; cat "$f" >&2; done
        cat g?????.time

        # Header of the merged BAMs: the first group's, @PG lines kept as MergeFinalBams' prune_pg_header does (optional).
        header_arg() {
            [ "~{prune_pg_header}" = true ] || return 0
            samtools view -H "$1" | awk '
                !/^@PG\t/ { print; next }
                /\tPN:minimap2(\t|$)/ { print; next }
                /\tPN:cudll_local_overlap(\t|$)/ { if (l == "") { l = $0; sub(/\tPP:[^\t]+/, "", l) } next }
                /\tPN:cudll_cross_locus(\t|$)/ { if (c == "") { c = $0; sub(/\tPP:[^\t]+/, "", c); sub(/\tPN:cudll_cross_locus/, "\tPN:cudll_cross_locus\tPP:cudll_local_overlap", c) } next }
                { next }
                END { if (l != "") print l; if (c != "") print c }' > "$2"
            echo "-h $2"
        }
        ls g?????.final.bam > final_list.txt
        samtools merge --no-PG --write-index -p -@ ~{effective_cpu} $(header_arg g00001.final.bam header_final.sam) -b final_list.txt \
            -o "~{output_prefix}.CUDLL.bam##idx##~{output_prefix}.CUDLL.bam.bai"
        if [ "$SUPP" = true ]; then
            ls g?????.nm.supp.bam g?????.mi.supp.bam > supp_list.txt
            samtools merge --no-PG --write-index -p -@ ~{effective_cpu} $(header_arg g00001.nm.supp.bam header_supp.sam) -b supp_list.txt \
                -o "~{output_prefix}.non_deduplicated_supplementary.bam##idx##~{output_prefix}.non_deduplicated_supplementary.bam.bai"
        fi
        if [ "$DSUPP" = true ]; then
            ls g?????.p2.supp.bam > dsupp_list.txt
            samtools merge --no-PG --write-index -p -@ ~{effective_cpu} $(header_arg g00001.p2.supp.bam header_dsupp.sam) -b dsupp_list.txt \
                -o "~{output_prefix}.deduplicated_corrected_supplementary.bam##idx##~{output_prefix}.deduplicated_corrected_supplementary.bam.bai"
        fi
        cat g?????.count | awk '{n += $1; s += $2} END {printf "%.0f\n", n > "read_count.txt"; printf "%.0f\n", s > "raw_read_count.txt"}'

        # Per-group outputs, named gNNNNN.<group>.* so the globs below list them in input order.
        if [ "$GROUP_OUT" = true ]; then
            while IFS=$'\t' read -r i name; do
                g=$(printf 'g%05d' "$i")
                mv "$g.final.bam" "$g.$name.consensus.homology_dedup.sorted.bam"; mv "$g.final.bam.bai" "$g.$name.consensus.homology_dedup.sorted.bam.bai"
            done < groups.idx
        fi
        echo "[groups] molecules $(cat read_count.txt), raw reads $(cat raw_read_count.txt)"
    >>>

    parameter_meta {
        input_bams: { localization_optional: true }
        input_bais: { localization_optional: true }
    }

    output {
        File merged_bam = "~{output_prefix}.CUDLL.bam"
        File merged_bai = "~{output_prefix}.CUDLL.bam.bai"
        File? non_deduplicated_supplementary_bam = "~{output_prefix}.non_deduplicated_supplementary.bam"
        File? non_deduplicated_supplementary_bai = "~{output_prefix}.non_deduplicated_supplementary.bam.bai"
        File? deduplicated_corrected_supplementary_bam = "~{output_prefix}.deduplicated_corrected_supplementary.bam"
        File? deduplicated_corrected_supplementary_bai = "~{output_prefix}.deduplicated_corrected_supplementary.bam.bai"
        File read_count_txt = "read_count.txt"
        File raw_read_count_txt = "raw_read_count.txt"
        # globs, not read_lines(): GCP Batch does not delocalize File outputs named only through read_lines
        Array[File] fusion_umi_tables = glob("g?????.*.fusion_umis.tsv.gz")
        Array[File] group_bams = glob("g?????.*.consensus.homology_dedup.sorted.bam")
        Array[File] group_bais = glob("g?????.*.consensus.homology_dedup.sorted.bam.bai")
        Array[File] pass1_bams = glob("g?????.*.consensus.sorted.bam")
        Array[File] pass1_bais = glob("g?????.*.consensus.sorted.bam.bai")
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
        # Counts of the merged inputs (one value per file, CudllGroups' read_count.txt / raw_read_count.txt), summed into the outputs.
        Array[File] read_count_files = []
        Array[File] raw_read_count_files = []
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

            samtools merge --no-PG --write-index -p -@ 8 -o ~{output_name}##idx##~{output_name}.bai "${merge_inputs[@]}"
        else
            samtools merge --no-PG --write-index -p -@ 8 -o ~{output_name}##idx##~{output_name}.bai ~{sep=' ' bams}
        fi

        if [ ~{length(read_count_files)} -gt 0 ]; then
            cat ~{sep=' ' read_count_files} | awk '{n += $1} END {printf "%.0f\n", n}' > read_count.txt
            cat ~{sep=' ' raw_read_count_files} | awk '{s += $1} END {printf "%.0f\n", s}' > raw_read_count.txt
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
        predefinedMachineType: "c3d-highcpu-8"
    }
}
