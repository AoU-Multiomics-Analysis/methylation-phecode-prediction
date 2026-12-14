version 1.0

workflow WgcnaSoftThreshold {
    input {
        File methylation
        File covariates
        Array[String]+ covariate_columns
        String docker_image
        String donor_id_column = "sample_id"
        Array[String] categorical_covariates = []
        String correlation = "pearson"
        Float max_p_outliers = 0.05
        Float fit_cutoff = 0.80
        Int correlation_block_size = 2500
        Int adjustment_memory_gb = 32
        Int adjustment_disk_gb = 100
        Int scan_cpu = 4
        Int scan_memory_gb = 16
        Int scan_disk_gb = 40
        Int summary_memory_gb = 16
        Int summary_disk_gb = 40
        String? cluster_network
        Int? cluster_power
        Int cluster_max_block_size = 3000
        Int cluster_min_module_size = 30
        Float cluster_merge_cut_height = 0.25
        Int cluster_cpu = 8
        Int cluster_memory_gb = 32
        Int cluster_disk_gb = 100
    }

    Boolean run_clustering = defined(cluster_network) || defined(cluster_power)
    String selected_network = select_first([cluster_network, ""])
    Int selected_power = select_first([cluster_power, 0])

    call AdjustMethylation {
        input:
            methylation = methylation,
            covariates = covariates,
            donor_id_column = donor_id_column,
            covariate_columns = covariate_columns,
            categorical_covariates = categorical_covariates,
            block_size = correlation_block_size,
            correlation = correlation,
            max_p_outliers = max_p_outliers,
            fit_cutoff = fit_cutoff,
            run_clustering = run_clustering,
            cluster_network = selected_network,
            cluster_power = selected_power,
            docker_image = docker_image,
            memory_gb = adjustment_memory_gb,
            disk_gb = adjustment_disk_gb
    }

    scatter (block_index in range(AdjustMethylation.block_count)) {
        call ScanConnectivity {
            input:
                residuals = AdjustMethylation.residuals,
                block_index = block_index,
                block_size = correlation_block_size,
                correlation = correlation,
                max_p_outliers = max_p_outliers,
                docker_image = docker_image,
                cpu = scan_cpu,
                memory_gb = scan_memory_gb,
                disk_gb = scan_disk_gb
        }
    }

    call SummarizeScan {
        input:
            connectivity_shards = ScanConnectivity.connectivity,
            fit_cutoff = fit_cutoff,
            docker_image = docker_image,
            memory_gb = summary_memory_gb,
            disk_gb = summary_disk_gb
    }

    if (run_clustering) {
        call ClusterModules {
            input:
                residuals = AdjustMethylation.residuals,
                scan_table = SummarizeScan.combined_table,
                network = selected_network,
                power = selected_power,
                correlation = correlation,
                max_p_outliers = max_p_outliers,
                max_block_size = cluster_max_block_size,
                min_module_size = cluster_min_module_size,
                merge_cut_height = cluster_merge_cut_height,
                docker_image = docker_image,
                cpu = cluster_cpu,
                memory_gb = cluster_memory_gb,
                disk_gb = cluster_disk_gb
        }
    }

    output {
        File residuals = AdjustMethylation.residuals
        File residualization_qc = AdjustMethylation.qc
        File signed_table = SummarizeScan.signed_table
        File unsigned_table = SummarizeScan.unsigned_table
        File combined_table = SummarizeScan.combined_table
        File power_recommendations = SummarizeScan.power_recommendations
        File soft_threshold_fit_plot = SummarizeScan.soft_threshold_fit_plot
        File connectivity_plot = SummarizeScan.connectivity_plot
        File? module_object = ClusterModules.module_object
        File? module_assignments = ClusterModules.module_assignments
        File? module_eigengenes = ClusterModules.module_eigengenes
    }
}

task AdjustMethylation {
    input {
        File methylation
        File covariates
        String donor_id_column
        Array[String]+ covariate_columns
        Array[String] categorical_covariates
        Int block_size
        String correlation
        Float max_p_outliers
        Float fit_cutoff
        Boolean run_clustering
        String cluster_network
        Int cluster_power
        String docker_image
        Int memory_gb
        Int disk_gb
    }

    command <<<
        set -euo pipefail
        methylation='~{sub("~{methylation}", "'", "'\"'\"'")}'
        covariates='~{sub("~{covariates}", "'", "'\"'\"'")}'
        for input_file in "$methylation" "$covariates"; do
            if [[ "$input_file" == *://* || ! -f "$input_file" || ! -r "$input_file" ]]; then
                printf '[adjust] Localization error. Cannot read local file %s\n' "$input_file" >&2
                exit 1
            fi
        done

        correlation='~{sub(correlation, "'", "'\"'\"'")}'
        case "$correlation" in
            pearson|bicor) ;;
            *) echo '[adjust] Set correlation to pearson or bicor.' >&2; exit 1 ;;
        esac
        cluster_network='~{sub(cluster_network, "'", "'\"'\"'")}'
        cluster_power='~{cluster_power}'
        if [[ '~{run_clustering}' == true ]] &&
           { [[ "$cluster_network" != signed && "$cluster_network" != unsigned ]] ||
             (( cluster_power < 1 || cluster_power > 30 )); }; then
            echo '[adjust] Set both cluster_network (signed or unsigned) and cluster_power (1 to 30).' >&2
            exit 1
        fi
        awk -v cutoff='~{fit_cutoff}' -v outliers='~{max_p_outliers}' 'BEGIN {
            if (cutoff <= 0 || cutoff >= 1 || outliers < 0 || outliers > 1) {
                print "[adjust] Set fit_cutoff in (0, 1) and max_p_outliers in [0, 1]." > "/dev/stderr"
                exit 1
            }
        }'

        echo '[adjust] Fit covariates for each segment.'
        export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
        Rscript --vanilla /opt/wgcna/prepare_residuals.R \
            --methylation "$methylation" \
            --covariates "$covariates" \
            --donor-id-column '~{sub(donor_id_column, "'", "'\"'\"'")}' \
            --covariate-columns "~{write_lines(covariate_columns)}" \
            --categorical-columns "~{write_lines(categorical_covariates)}" \
            --block-size '~{block_size}'
        echo '[adjust] Saved residual matrix and covariate fit statistics.'
    >>>

    runtime {
        docker: docker_image
        cpu: 2
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_gb} HDD"
    }

    output {
        File residuals = "residuals.rds"
        File qc = "residualization_qc.tsv"
        Int block_count = read_int("block_count.txt")
    }
}

task ScanConnectivity {
    input {
        File residuals
        Int block_index
        Int block_size
        String correlation
        Float max_p_outliers
        String docker_image
        Int cpu
        Int memory_gb
        Int disk_gb
    }

    command <<<
        set -euo pipefail
        residuals='~{sub("~{residuals}", "'", "'\"'\"'")}'
        if [[ "$residuals" == *://* || ! -f "$residuals" || ! -r "$residuals" ]]; then
            printf '[scan] Localization error. Cannot read local file %s\n' "$residuals" >&2
            exit 1
        fi

        echo '[scan] Calculate signed and unsigned connectivity for block ~{block_index}.'
        export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
        Rscript --vanilla /opt/wgcna/scan_connectivity.R \
            --residuals "$residuals" \
            --block-index '~{block_index}' \
            --block-size '~{block_size}' \
            --threads '~{cpu}' \
            --correlation '~{sub(correlation, "'", "'\"'\"'")}' \
            --max-p-outliers '~{max_p_outliers}'
        echo '[scan] Saved partial connectivity for block ~{block_index}.'
    >>>

    runtime {
        docker: docker_image
        cpu: cpu
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_gb} HDD"
    }

    output {
        File connectivity = "connectivity.rds"
    }
}

task SummarizeScan {
    input {
        Array[File] connectivity_shards
        Float fit_cutoff
        String docker_image
        Int memory_gb
        Int disk_gb
    }

    command <<<
        set -euo pipefail
        cat > shard_paths.txt <<'WGCNA_LOCALIZED_SHARDS'
        ~{sep="\n" connectivity_shards}
        WGCNA_LOCALIZED_SHARDS
        if (( ~{length(connectivity_shards)} == 0 )); then
            echo '[summary] The scan did not supply connectivity shards.' >&2
            exit 1
        fi
        while IFS= read -r shard; do
            if [[ "$shard" == *://* || ! -f "$shard" || ! -r "$shard" ]]; then
                printf '[summary] Localization error. Cannot read local shard %s\n' "$shard" >&2
                exit 1
            fi
        done < shard_paths.txt

        echo '[summary] Combine connectivity across all segments and fit each network.'
        Rscript --vanilla /opt/wgcna/summarize_scan.R \
            --shard-list shard_paths.txt \
            --fit-cutoff '~{fit_cutoff}'
        echo '[summary] Saved tables and plots.'
    >>>

    runtime {
        docker: docker_image
        cpu: 2
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_gb} HDD"
    }

    output {
        File signed_table = "signed.tsv"
        File unsigned_table = "unsigned.tsv"
        File combined_table = "soft_threshold_scan.tsv"
        File power_recommendations = "power_recommendations.tsv"
        File soft_threshold_fit_plot = "soft_threshold_fit.png"
        File connectivity_plot = "connectivity.png"
    }
}

task ClusterModules {
    input {
        File residuals
        File scan_table
        String network
        Int power
        String correlation
        Float max_p_outliers
        Int max_block_size
        Int min_module_size
        Float merge_cut_height
        String docker_image
        Int cpu
        Int memory_gb
        Int disk_gb
    }

    command <<<
        set -euo pipefail
        residuals='~{sub("~{residuals}", "'", "'\"'\"'")}'
        scan_table='~{sub("~{scan_table}", "'", "'\"'\"'")}'
        for input_file in "$residuals" "$scan_table"; do
            if [[ "$input_file" == *://* || ! -f "$input_file" || ! -r "$input_file" ]]; then
                printf '[cluster] Localization error. Cannot read local file %s\n' "$input_file" >&2
                exit 1
            fi
        done

        echo '[cluster] Build one WGCNA module network from the residual matrix.'
        export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
        Rscript --vanilla /opt/wgcna/cluster_modules.R \
            --residuals "$residuals" \
            --network '~{sub(network, "'", "'\"'\"'")}' \
            --power '~{power}' \
            --correlation '~{sub(correlation, "'", "'\"'\"'")}' \
            --max-p-outliers '~{max_p_outliers}' \
            --threads '~{cpu}' \
            --max-block-size '~{max_block_size}' \
            --min-module-size '~{min_module_size}' \
            --merge-cut-height '~{merge_cut_height}'
        echo '[cluster] Saved the module model and its tables.'
    >>>

    runtime {
        docker: docker_image
        cpu: cpu
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_gb} HDD"
    }

    output {
        File module_object = "wgcna_modules.rds"
        File module_assignments = "module_assignments.tsv"
        File module_eigengenes = "module_eigengenes.tsv"
    }
}
