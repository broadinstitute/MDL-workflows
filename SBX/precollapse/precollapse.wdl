version 1.0

# Pre-alignment collapse (step 2): reads sharing CB+UMI are collapsed into consensus records before alignment.
# Input = the bucket-ordered unaligned BAMs of step 1 (BarcodeExtractAndCorrect with out_format = "bam" and buckets > 0) and their
# .bkt indexes. A planning task cuts the bucket range into contiguous intervals of about target_reads_per_shard reads (summed over
# every input file, so several runs of one library can be collapsed together if their step 1 used the same buckets); each shard
# reads its byte range of every BAM straight from GCS (no localization) and writes cDNA-oriented consensus records (FASTQ, BGZF)
# for the alignment step. Optionally a calibration run first measures the error profile on the families of the first
# calibration_reads reads (a range of whole buckets, independent of the shard size) and writes the tie tables every shard then uses;
# tie_tables_file given instead (e.g. another library's calibration when this one has too few deep families) skips it.
# Each shard is cut again into batches of whole buckets (a CB never spans buckets); collapse loads, collapses and frees one batch at
# a time, so its memory follows the largest batch, not the shard, and the shard size only sets the task length.
# The batch size follows the machine's RAM and the library's BAM bytes per read (PacBio reads take ~2x the bytes of SBX reads) unless
# batch_reads is given.
# Alternative input, cb_sorted_bam: one BAM sorted by cell barcode (samtools sort -t CB; e.g. a Kinnex pool's <pool>.CB_sorted.bam from
# isoseq, barcode and UMI already in tags). plan_cb_ranges.py probes it at evenly spaced byte positions and cuts it where the CB changes
# (BGZF virtual offsets); each shard reads its ranges in place, as with step-1 BAMs. Reads, bases and batch sizes are then estimates
# from the sampled blocks, and collapse checks that every range ends exactly at its end offset. Needs precollapse >= 0.3.8.
# Consecutive shards are then grouped up to target_records_per_group records: one group = one alignment task and, sorted, one
# CUDLL input (shards hold disjoint bucket intervals, so every CB is in exactly one group; no barcode re-sharding needed).

workflow PreAlignmentCollapse {
    input {
        # step-1 outputs: group_reads (bam) and bucket_indexes, same nesting and order (or cb_sorted_bam instead)
        Array[Array[File]] step1_bams = []
        Array[Array[File]] step1_bucket_indexes = []
        # instead of step 1: one BAM sorted by the barcode tag, read in place (local or gs://); precollapse >= 0.3.8
        File? cb_sorted_bam
        String? cb_sorted_orient             # rc | seq: its reads vs the sequencing frame; default: the @CO orient= header line, else cDNA orientation (isoseq: rc for 3p, seq for 5p)
        String barcode_tag = "CB"            # collapse --barcode
        String umi_tag = "UB"                # collapse --umi (isoseq tag writes the UMI as XM)
        String? exclude_flags                # collapse -F: skip reads with any of these flag bits, e.g. "0x200" (QC-fail); precollapse >= 0.3.9
        String? keep_tags                    # collapse --keep-tags: the only input tags carried to the records, e.g. "XC,CR,RG,rq" (barcode / UMI and collapse's own tags always); unset = all but aligner tags. Kinnex: drops MM/ML etc., about half the collapse memory; precollapse >= 0.3.9
        Float? gib_per_gbase                 # RAM model slope (peak GiB ~ 1.94 + slope x Gbases of the largest batch, 8 threads): default 1.27 for step-1 BAMs, 2.8 for cb_sorted_bam (Kinnex isoseq BAMs carry large per-read tags; BrCa_NeoMET_15, 8 threads: 7.7 GiB at 2.48 Gbases, 14.9 GiB at 4.86), 1.27 for cb_sorted_bam with keep_tags (3.3 GiB at 2.50, 6.1 GiB at 4.86)
        String sample_name
        String priming                       # 5p | 3p (library); reads are processed as sequenced, records are written in cDNA orientation

        Int target_reads_per_shard = 60000000 # task length: ~2.7 CPU-min per M reads (5p), ~21 min on c3d-highcpu-8
        Int? batch_reads                     # reads loaded at once (a bucket larger than this is its own batch); default: (RAM / 2 - 1 GB) / 3.5 GB per GB of step-1 BAM, in reads at the library's mean bytes per read; 0 = whole shard
        Int? batch_bases                     # optional: also close a batch when its bases (sum of read lengths) would pass this; needs step-1 bucket indexes with a bases column (#bucket_index 2, barcode_extract_and_correct >= the bases release) and precollapse >= 0.3.7, else ignored with a warning. Peak RAM ~ 1.94 + 1.27 GiB per Gbase of the largest batch (8 threads): c3d-highcpu-8 -> ~10000000000. Unset = reads only (same plan as before)
        Boolean calibrate = true             # tie tables from the families of the first calibration_reads reads (else the tables compiled into collapse)
        Int calibration_reads = 60000000     # collapse needs >= 100 M evaluated bases in families of >= 6 reads, else it writes the compiled tables
        File? tie_tables_file                # given: used by every shard, no calibration run
        String platform = "sbx"              # sbx | pacbio (collapse --platform): the built-in tie tables, used when no tie_tables_file is given and calibration is off, and written by a calibration whose families hold < 100 M evaluated bases (sbx: one table; pacbio: 5p / 3p tables by priming). Not sbx: precollapse >= 0.3.8
        Int ref_end_tol = 2
        Int target_records_per_group = 6000000 # records per alignment / CUDLL group (a shard above it is its own group)
        String extra_collapse_args = ""

        String machine_type = "c3d-highcpu-8" # 16 GB; base machine of every collapse shard (threads follow the machine's vCPUs)
        # shards whose predicted peak RAM does not fit machine_type get the smallest of these that fits (keep the vCPU count: the RAM model
        # was measured at 8 threads); [] = machine_type for every shard. Needs precollapse >= 0.3.7 (largest-batch columns in the plan)
        Array[String] larger_machine_types = ["c3d-standard-8", "c3d-highmem-8"]
        Int preemptible = 3
        String docker                       # precollapse >= 0.3.7: bounded GCS range reads, bases-aware plan, per-shard machine (>= 0.3.2 runs, base machine only)
    }

    Array[File] bams = if defined(cb_sorted_bam) then [select_first([cb_sorted_bam])] else flatten(step1_bams)
    Array[File] bucket_indexes = flatten(step1_bucket_indexes)
    Float slope = select_first([gib_per_gbase, if defined(cb_sorted_bam) then (if defined(keep_tags) then 1.27 else 2.8) else 1.27])
    String tag_args = "--barcode " + barcode_tag + " --umi " + umi_tag + (if platform == "sbx" then "" else " --platform " + platform)
                      + (if defined(exclude_flags) then " -F " + select_first([exclude_flags]) else "") + (if defined(keep_tags) then " --keep-tags " + select_first([keep_tags]) else "")

    call Plan_Shards {
        input:
            bams = bams,
            bucket_indexes = bucket_indexes,
            cb_sorted_bam = cb_sorted_bam,
            cb_sorted_orient = cb_sorted_orient,
            priming = priming,
            barcode_tag = barcode_tag,
            gib_per_gbase = slope,
            umi_tag = umi_tag,
            n_step1 = length(flatten(step1_bams)) + length(bucket_indexes),
            target_reads = target_reads_per_shard,
            calibration_reads = calibration_reads,
            batch_reads = batch_reads,
            batch_bases = batch_bases,
            machine_type = machine_type,
            larger_machine_types = larger_machine_types,
            docker = docker
    }

    if (calibrate && !defined(tie_tables_file)) {
        call Collapse_Shard as calibration {
            input:
                manifest = Plan_Shards.calibration_manifest,
                bams = bams,
                priming = priming,
                out_name = sample_name + ".calibration",
                write_tie_tables = true,
                ref_end_tol = ref_end_tol,
                extra_args = tag_args + " " + extra_collapse_args,
                machine_type = Plan_Shards.calibration_machine,
                preemptible = preemptible,
                docker = docker
        }
    }

    File? tables_used = if defined(tie_tables_file) then tie_tables_file else calibration.tie_tables

    scatter (i in range(length(Plan_Shards.manifests))) {
        call Collapse_Shard {
            input:
                manifest = Plan_Shards.manifests[i],
                bams = bams,
                priming = priming,
                out_name = sample_name + ".shard" + (i + 1),
                tie_tables_in = tables_used,
                ref_end_tol = ref_end_tol,
                extra_args = tag_args + " " + extra_collapse_args,
                machine_type = Plan_Shards.shard_machines[i],
                preemptible = preemptible,
                docker = docker
        }
    }

    call Group_Shards {
        input:
            logs = Collapse_Shard.log,
            target_records = target_records_per_group,
            docker = docker
    }

    scatter (g in range(length(Group_Shards.groups))) {
        scatter (i in Group_Shards.groups[g]) {
            File group_member = Collapse_Shard.records[i]
        }
        Array[File] group_fastq_list = group_member
        String group_name = sample_name + ".group" + (g + 1)
        File group_header = select_first([Collapse_Shard.header_lines[0]])
    }

    output {
        Array[File] collapsed_fastqs = Collapse_Shard.records
        # for Minimap2_LR_fastq_list_from_set: sample_names, fastq_pairs, header_lines
        Array[String] group_names = group_name
        Array[Array[File]] group_fastqs = group_fastq_list
        Array[File] group_headers = group_header
        File group_plan = Group_Shards.summary
        Array[File] collapse_stats = Collapse_Shard.log
        File shard_plan = Plan_Shards.summary
        File shard_machine_plan = Plan_Shards.machine_plan # per shard: largest batch, predicted peak RAM, machine
        File? tie_tables = tables_used # the calibration's or tie_tables_file
        File? error_profile = calibration.profile
        # SAM @CO lines (priming=, output_orient=) for the aligned records BAM: minimap2 headerLines input
        File? records_header = Collapse_Shard.header_lines[0]
    }
}

task Plan_Shards {
    input {
        Array[File] bams           # not localized: only their paths go into the manifests
        Array[File] bucket_indexes # small: not localized, fetched in parallel by the command
        File? cb_sorted_bam        # instead of bams + bucket_indexes: probed by byte ranges, not localized
        String? cb_sorted_orient
        String priming
        String barcode_tag
        String umi_tag
        Float gib_per_gbase
        Int n_step1                # step-1 BAMs + bucket indexes given (must be 0 with cb_sorted_bam)
        Int target_reads
        Int calibration_reads
        Int? batch_reads
        Int? batch_bases
        String machine_type
        Array[String] larger_machine_types
        String docker
    }

    parameter_meta {
        bams: { localization_optional: true }
        bucket_indexes: { localization_optional: true }
        cb_sorted_bam: { localization_optional: true }
    }

    command <<<
        set -euo pipefail
        # gs:// inputs are fetched here in parallel (Cromwell localizes many small files one by one, ~2 s each); local paths are used as given
        fetch_list() { # $1 = list of paths, $2 = dir; writes the local paths, same order, to stdout
          python3 - "$1" "$2" <<'PY'
        import concurrent.futures as cf, json, os, sys, time, urllib.parse, urllib.request
        paths, out = open(sys.argv[1]).read().split(), sys.argv[2]
        os.makedirs(out, exist_ok=True)
        tok = os.environ.get("GCS_OAUTH_TOKEN")
        if not tok and any(p.startswith("gs://") for p in paths):
            r = urllib.request.Request("http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token", headers={"Metadata-Flavor": "Google"})
            tok = json.load(urllib.request.urlopen(r, timeout=30))["access_token"]
        def get(ip):
            i, p = ip
            if not p.startswith("gs://"): return p
            b, o = p[5:].split("/", 1)
            dst = os.path.join(out, f"{i:06d}_{os.path.basename(o)}")
            url = f"https://storage.googleapis.com/storage/v1/b/{b}/o/{urllib.parse.quote(o, safe='')}?alt=media"
            for a in range(5):
                try:
                    with urllib.request.urlopen(urllib.request.Request(url, headers={"Authorization": "Bearer " + tok}), timeout=60) as r, open(dst, "wb") as f: f.write(r.read())
                    return dst
                except Exception as e:
                    if a == 4: sys.exit(f"cannot fetch {p}: {e}")
                    time.sleep(2 ** a)
        with cf.ThreadPoolExecutor(32) as ex: print("\n".join(ex.map(get, enumerate(paths))))
        PY
        }
        cb="~{if defined(cb_sorted_bam) then select_first([cb_sorted_bam]) else ""}"
        if [ -n "$cb" ]; then
          [ ~{n_step1} -eq 0 ] || { echo "cb_sorted_bam replaces step1_bams / step1_bucket_indexes: give one or the other" >&2; exit 1; }
          mt=~{machine_type}; v=${mt##*-}
          [[ "$v" =~ ^[0-9]+$ ]] || { echo "cannot derive RAM from machine type $mt: set batch_bases" >&2; exit 1; }
          case "$mt" in *-highcpu-*) gb=$((v * 2)) ;; *-standard-*) gb=$((v * 4)) ;; *-highmem-*) gb=$((v * 8)) ;; *) gb=0 ;; esac
          [ "$gb" -gt 0 ] || { echo "cannot derive RAM from machine type $mt: set batch_bases" >&2; exit 1; }
          # batch bases whose predicted peak (1.94 + slope GiB per Gbase, envelope x 1.08 + 0.5) fits machine_type, unless batch_bases is given
          bb=~{if defined(batch_bases) then select_first([batch_bases]) else 0}
          [ "$bb" -gt 0 ] || bb=$(python3 -c "print(int(max(((($gb * 0.976) - 0.5) / 1.08 - 1.94) / ~{gib_per_gbase}, 0.5) * 1e9))")
          # without cb_sorted_orient and an @CO orient= header line: cDNA-oriented reads (isoseq), reverse complemented for 3p, as sequenced for 5p
          odef=$([ "~{priming}" = 3p ] && echo rc || echo seq)
          echo "machine $mt, batch_bases $bb (slope ~{gib_per_gbase} GiB per Gbase)" | tee batch_reads.txt
          plan_cb_ranges.py --bam "$cb" ~{"--orient " + cb_sorted_orient} --orient-default $odef --barcode-tag ~{barcode_tag} --umi-tag ~{umi_tag} \
            --target-reads ~{target_reads} --batch-bases $bb ~{"--batch-reads " + batch_reads} --calib-reads ~{calibration_reads} --threads 32
          bpr=1 # unused: the plan has bases
        else
        fetch_list ~{write_lines(bucket_indexes)} bkt > bkt.list
        paste ~{write_lines(bams)} bkt.list > files.tsv
        bpr=$(xargs cat < bkt.list | awk -F '\t' '!/^#/ && $1 != "bucket" {b += $3; r += $4} END {printf "%.0f", r ? b / r : 0}')
        [ "$bpr" -gt 0 ] || { echo "no reads in the bucket indexes" >&2; exit 1; }
        batch=~{if defined(batch_reads) then select_first([batch_reads]) else -1}
        if [ "$batch" -lt 0 ]; then
          # half the collapse machine's RAM, 1 GB kept back, 3.5 GB per GB of step-1 BAM (measured peaks: SBX 0.55 GB per M reads at
          # 156-230 B/read; PacBio > 1.25 GB per M reads at ~440 B/read), in reads at this library's mean BAM bytes per read
          mt=~{machine_type}; v=${mt##*-}
          case "$mt" in *-highcpu-*) gb=$((v * 2)) ;; *-standard-*) gb=$((v * 4)) ;; *-highmem-*) gb=$((v * 8)) ;; *) gb=0 ;; esac
          if ! [[ "$v" =~ ^[0-9]+$ ]] || [ "$gb" -eq 0 ]; then echo "cannot derive RAM from machine type $mt: set batch_reads" >&2; exit 1; fi
          batch=$(( (gb * 500 - 1000) * 10000000 / 35 / bpr )); [ "$batch" -ge 1000000 ] || batch=1000000
        fi
        echo "machine ~{machine_type}, BAM bytes per read ${bpr:-n/a}, batch_reads $batch" | tee batch_reads.txt
        plan_buckets.py --files files.tsv --target-reads ~{target_reads} --batch-reads $batch ~{"--batch-bases " + batch_bases} --prefix shard_
        # calibration range: the first interval of a cut at calibration_reads
        plan_buckets.py --files files.tsv --target-reads ~{calibration_reads} --batch-reads $batch ~{"--batch-bases " + batch_bases} --prefix calib_
        fi
        # collapse machine per shard: predicted peak RAM of its largest batch (loaded one at a time), measured at 8 threads on 2,258 SBX
        # shards + PacBio outcomes (SBX_preprocess_dec2026 analysis/collapse_memory_model): with bases (version-2 step-1 indexes)
        # 1.94 + gib_per_gbase (1.27 for step-1 BAMs) GiB per Gbase; else max(1.73 + 0.52 GiB per M reads, 1.46 + 3.10 GiB per GB of BAM at the library's mean bytes
        # per read). Envelope x 1.08 + 0.5 GiB; smallest machine whose RAM covers it. Plans without largest-batch columns (precollapse
        # < 0.3.7) keep machine_type everywhere.
        python3 - "~{machine_type}" "$bpr" ~{gib_per_gbase} ~{sep=" " larger_machine_types} <<'PY'
        import csv, sys
        base, bpr, slope, larger = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4:]
        def gib(mt): # usable GiB of the machine's nominal GB (c3d-highcpu-8: 16 GB -> 15.62 GiB visible)
            fam, _, v = mt.rpartition("-")
            per = next((g for k, g in (("highcpu", 2), ("standard", 4), ("highmem", 8)) if fam.endswith(k)), 0)
            if not per or not v.isdigit(): sys.exit(f"cannot derive RAM from machine type {mt}")
            return int(v) * per * 0.976
        cands = [base] + sorted((m for m in larger if gib(m) > gib(base)), key=gib)
        for prefix in ("shard_", "calib_"):
            rows = list(csv.DictReader(open(f"{prefix}summary.tsv"), delimiter="\t"))
            have = bool(rows) and "max_batch_reads" in rows[0]
            if not have and len(cands) > 1: print(f"warning: {prefix}summary.tsv has no largest-batch columns (precollapse < 0.3.7): {base} for every shard", file=sys.stderr)
            with open(f"{prefix}machines.txt", "w") as o, open(f"{prefix}machines.tsv", "w") as t:
                t.write("shard\tmax_batch_reads\tmax_batch_bases\tpredicted_gib\tenvelope_gib\tmachine\n")
                for r in rows:
                    m, pred, env = base, "NA", "NA"
                    if have:
                        mr, b = int(r["max_batch_reads"]) / 1e6, r["max_batch_bases"]
                        pred = 1.94 + slope * int(b) / 1e9 if b not in ("", "NA") else max(1.73 + 0.5195 * mr, 1.456 + 3.095 * mr * bpr / 1e3)
                        env = pred * 1.08 + 0.5
                        m = next((c for c in cands if gib(c) >= env), cands[-1])
                        if gib(m) < env: print(f"warning: {prefix}{r['shard']}: {env:.1f} GiB needed, more than {m} ({gib(m):.1f} GiB)", file=sys.stderr)
                        pred, env = f"{pred:.2f}", f"{env:.2f}"
                    o.write(m + "\n"); t.write(f"{r['shard']}\t{r.get('max_batch_reads', 'NA')}\t{r.get('max_batch_bases', 'NA')}\t{pred}\t{env}\t{m}\n")
            ms = [l.split("\t")[-1].strip() for l in open(f"{prefix}machines.tsv")][1:]
            print(f"{prefix}: " + ", ".join(f"{ms.count(c)} x {c}" for c in cands if ms.count(c)), file=sys.stderr)
        PY
    >>>

    output {
        # glob, not read_lines: GCP Batch does not delocalize files named only through read_lines(); zero-padded names sort in shard order
        Array[File] manifests = glob("shard_[0-9][0-9][0-9][0-9].tsv")
        File summary = "shard_summary.tsv"
        File calibration_manifest = "calib_0001.tsv"
        Array[String] shard_machines = read_lines("shard_machines.txt") # collapse machine per shard (manifest order)
        String calibration_machine = read_lines("calib_machines.txt")[0]
        File machine_plan = "shard_machines.tsv"
    }

    runtime {
        docker: docker
        cpu: 1
        memory: "8 GB"   # reads every step-1 bucket index: 1.74 GB peak at 2,004 indexes (2 GB VMs hung: VMReportingTimeout)
        disks: "local-disk 10 HDD"
        preemptible: 3
    }
}

task Group_Shards {
    input {
        Array[File] logs # collapse logs, shard order ("[collapse] records N;"); not localized, fetched in parallel by the command
        Int target_records
        String docker
    }

    parameter_meta {
        logs: { localization_optional: true }
    }

    command <<<
        set -euo pipefail
        # gs:// inputs are fetched here in parallel (Cromwell localizes many small files one by one, ~2 s each); local paths are used as given
        fetch_list() { # $1 = list of paths, $2 = dir; writes the local paths, same order, to stdout
          python3 - "$1" "$2" <<'PY'
        import concurrent.futures as cf, json, os, sys, time, urllib.parse, urllib.request
        paths, out = open(sys.argv[1]).read().split(), sys.argv[2]
        os.makedirs(out, exist_ok=True)
        tok = os.environ.get("GCS_OAUTH_TOKEN")
        if not tok and any(p.startswith("gs://") for p in paths):
            r = urllib.request.Request("http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token", headers={"Metadata-Flavor": "Google"})
            tok = json.load(urllib.request.urlopen(r, timeout=30))["access_token"]
        def get(ip):
            i, p = ip
            if not p.startswith("gs://"): return p
            b, o = p[5:].split("/", 1)
            dst = os.path.join(out, f"{i:06d}_{os.path.basename(o)}")
            url = f"https://storage.googleapis.com/storage/v1/b/{b}/o/{urllib.parse.quote(o, safe='')}?alt=media"
            for a in range(5):
                try:
                    with urllib.request.urlopen(urllib.request.Request(url, headers={"Authorization": "Bearer " + tok}), timeout=60) as r, open(dst, "wb") as f: f.write(r.read())
                    return dst
                except Exception as e:
                    if a == 4: sys.exit(f"cannot fetch {p}: {e}")
                    time.sleep(2 ** a)
        with cf.ThreadPoolExecutor(32) as ex: print("\n".join(ex.map(get, enumerate(paths))))
        PY
        }
        fetch_list ~{write_lines(logs)} logs > logs.list
        python3 - ~{target_records} $(cat logs.list) <<'PY'
        import json, re, sys
        target, logs = int(sys.argv[1]), sys.argv[2:]
        n = []
        for f in logs:
            m = re.findall(r"\] records (\d+);", open(f).read())
            if not m: sys.exit(f"{f}: no record count")
            n.append(int(m[-1]))
        groups, cur, acc = [], [], 0
        for i, r in enumerate(n): # consecutive shards; close a group when the next shard would pass the target
            if cur and acc + r > target: groups.append(cur); cur, acc = [], 0
            cur.append(i); acc += r
        if cur: groups.append(cur)
        json.dump(groups, open("groups.json", "w"))
        with open("group_plan.tsv", "w") as o:
            o.write("group\tshards\trecords\n")
            for g, idx in enumerate(groups, 1): o.write(f"{g}\t{','.join(str(i + 1) for i in idx)}\t{sum(n[i] for i in idx)}\n")
        PY
    >>>

    output {
        Array[Array[Int]] groups = read_json("groups.json")
        File summary = "group_plan.tsv"
    }

    runtime {
        docker: docker
        cpu: 1
        memory: "1 GB"
        disks: "local-disk 10 HDD"
        preemptible: 3
    }
}

task Collapse_Shard {
    input {
        File manifest
        Array[File] bams # read by byte range from GCS (paths in the manifest); declared so the workflow tracks them as files
        String priming
        String out_name
        File? tie_tables_in
        Boolean write_tie_tables = false
        Int ref_end_tol
        String extra_args
        String machine_type
        Int preemptible
        String docker
    }

    parameter_meta {
        bams: { localization_optional: true }
    }

    command <<<
        set -euo pipefail
        if grep -q $'^gs://' ~{manifest}; then
          # short-lived tokens of the VM's service account (metadata server; no key), refreshed every 2 min: collapse >= 0.3.2 sends
          # the current one with each range request (GCS_TOKEN_FILE) and retries refused requests; older images use GCS_OAUTH_TOKEN
          token() { curl -sf -H 'Metadata-Flavor: Google' \
            http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token \
            | python3 -c 'import json, sys; print(json.load(sys.stdin)["access_token"])'; }
          token > gcs_token
          export GCS_TOKEN_FILE=$PWD/gcs_token GCS_OAUTH_TOKEN=$(cat gcs_token)
          ( while sleep 120; do token > gcs_token.tmp && mv gcs_token.tmp gcs_token; done ) > /dev/null 2>&1 &
          trap "kill $! 2> /dev/null" EXIT
        fi
        if [[ "~{write_tie_tables}" == true ]]; then
          collapse -p ~{priming} -t $(nproc) --ref-end-tol ~{ref_end_tol} ~{extra_args} --ranges ~{manifest} \
            --write-tie-tables ~{out_name}.tie_tables.txt --profile-out ~{out_name}.profile.tsv -o /dev/null 2> ~{out_name}.log
          : > ~{out_name}.fastq.gz
        else
          collapse -p ~{priming} -t $(nproc) --ref-end-tol ~{ref_end_tol} ~{extra_args} --ranges ~{manifest} \
            ~{if defined(tie_tables_in) then "--tie-tables " + tie_tables_in else ""} --header-out ~{out_name}.header.sam \
            -o ~{out_name}.fastq.gz 2> ~{out_name}.log
        fi
        tail -n 3 ~{out_name}.log
    >>>

    output {
        File records = "~{out_name}.fastq.gz"
        File log = "~{out_name}.log"
        File? tie_tables = "~{out_name}.tie_tables.txt"
        File? profile = "~{out_name}.profile.tsv"
        File? header_lines = "~{out_name}.header.sam"
    }

    # cpu/memory omitted: GCP Batch mishandles predefinedMachineType together with explicit cpu/memory
    runtime {
        docker: docker
        predefinedMachineType: machine_type
        disks: "local-disk 50 SSD"
        preemptible: preemptible
    }
}
