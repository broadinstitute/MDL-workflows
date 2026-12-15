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
# Consecutive shards are then grouped up to target_records_per_group records: one group = one alignment task and, sorted, one
# CUDLL input (shards hold disjoint bucket intervals, so every CB is in exactly one group; no barcode re-sharding needed).

workflow PreAlignmentCollapse {
    input {
        # step-1 outputs: group_reads (bam) and bucket_indexes, same nesting and order
        Array[Array[File]] step1_bams
        Array[Array[File]] step1_bucket_indexes
        String sample_name
        String priming                       # 5p | 3p (library); reads are processed as sequenced, records are written in cDNA orientation

        Int target_reads_per_shard = 60000000 # task length: ~2.7 CPU-min per M reads (5p), ~21 min on c3d-highcpu-8
        Int? batch_reads                     # reads loaded at once (a bucket larger than this is its own batch); default: (RAM / 2 - 1 GB) / 3.5 GB per GB of step-1 BAM, in reads at the library's mean bytes per read; 0 = whole shard
        Int? batch_bases                     # optional: also close a batch when its bases (sum of read lengths) would pass this; needs step-1 bucket indexes with a bases column (#bucket_index 2, barcode_extract_and_correct >= the bases release) and precollapse >= 0.3.7, else ignored with a warning. Peak RAM ~ 1.94 + 1.27 GiB per Gbase of the largest batch (8 threads): c3d-highcpu-8 -> ~10000000000. Unset = reads only (same plan as before)
        Boolean calibrate = true             # tie tables from the families of the first calibration_reads reads (else the tables compiled into collapse)
        Int calibration_reads = 60000000     # collapse needs >= 100 M evaluated bases in families of >= 6 reads, else it writes the compiled tables
        File? tie_tables_file                # given: used by every shard, no calibration run
        Int ref_end_tol = 2
        Int target_records_per_group = 6000000 # records per alignment / CUDLL group (a shard above it is its own group)
        String extra_collapse_args = ""

        String machine_type = "c3d-highcpu-8" # 16 GB; fallback c3d-highcpu-16 (threads follow the machine's vCPUs)
        Int preemptible = 3
        String docker                       # precollapse >= 0.3.2: GCS range reads retried, token refreshed
    }

    Array[File] bams = flatten(step1_bams)
    Array[File] bucket_indexes = flatten(step1_bucket_indexes)

    call Plan_Shards {
        input:
            bams = bams,
            bucket_indexes = bucket_indexes,
            target_reads = target_reads_per_shard,
            calibration_reads = calibration_reads,
            batch_reads = batch_reads,
            batch_bases = batch_bases,
            machine_type = machine_type,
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
                extra_args = extra_collapse_args,
                machine_type = machine_type,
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
                extra_args = extra_collapse_args,
                machine_type = machine_type,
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
        Int target_reads
        Int calibration_reads
        Int? batch_reads
        Int? batch_bases
        String machine_type
        String docker
    }

    parameter_meta {
        bams: { localization_optional: true }
        bucket_indexes: { localization_optional: true }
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
        fetch_list ~{write_lines(bucket_indexes)} bkt > bkt.list
        paste ~{write_lines(bams)} bkt.list > files.tsv
        batch=~{if defined(batch_reads) then select_first([batch_reads]) else -1}
        if [ "$batch" -lt 0 ]; then
          # half the collapse machine's RAM, 1 GB kept back, 3.5 GB per GB of step-1 BAM (measured peaks: SBX 0.55 GB per M reads at
          # 156-230 B/read; PacBio > 1.25 GB per M reads at ~440 B/read), in reads at this library's mean BAM bytes per read
          mt=~{machine_type}; v=${mt##*-}
          case "$mt" in *-highcpu-*) gb=$((v * 2)) ;; *-standard-*) gb=$((v * 4)) ;; *-highmem-*) gb=$((v * 8)) ;; *) gb=0 ;; esac
          if ! [[ "$v" =~ ^[0-9]+$ ]] || [ "$gb" -eq 0 ]; then echo "cannot derive RAM from machine type $mt: set batch_reads" >&2; exit 1; fi
          bpr=$(xargs cat < bkt.list | awk -F '\t' '!/^#/ && $1 != "bucket" {b += $3; r += $4} END {printf "%.0f", r ? b / r : 0}')
          [ "$bpr" -gt 0 ] || { echo "no reads in the bucket indexes" >&2; exit 1; }
          batch=$(( (gb * 500 - 1000) * 10000000 / 35 / bpr )); [ "$batch" -ge 1000000 ] || batch=1000000
        fi
        echo "machine ~{machine_type}, BAM bytes per read ${bpr:-n/a}, batch_reads $batch" | tee batch_reads.txt
        plan_buckets.py --files files.tsv --target-reads ~{target_reads} --batch-reads $batch ~{"--batch-bases " + batch_bases} --prefix shard_
        # calibration range: the first interval of a cut at calibration_reads
        plan_buckets.py --files files.tsv --target-reads ~{calibration_reads} --batch-reads $batch ~{"--batch-bases " + batch_bases} --prefix calib_
    >>>

    output {
        # glob, not read_lines: GCP Batch does not delocalize files named only through read_lines(); zero-padded names sort in shard order
        Array[File] manifests = glob("shard_[0-9][0-9][0-9][0-9].tsv")
        File summary = "shard_summary.tsv"
        File calibration_manifest = "calib_0001.tsv"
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
