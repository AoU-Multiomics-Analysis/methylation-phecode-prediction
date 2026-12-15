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
        Int correlation_block_size = 500
        Int adjustment_memory_gb = 32
        Int adjustment_disk_gb = 100
        Int scan_cpu = 1
        Int scan_memory_gb = 32
        Int? signed_scan_memory_gb
        Int? unsigned_scan_memory_gb
        Int scan_disk_gb = 40
        Int summary_memory_gb = 4
        Int summary_disk_gb = 10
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
    Boolean cluster_settings_valid = !run_clustering || (
        (selected_network == "signed" || selected_network == "unsigned") &&
        selected_power >= 1 && selected_power <= 30
    )

    call PrepareResiduals {
        input:
            methylation = methylation,
            covariates = covariates,
            donor_id_column = donor_id_column,
            covariate_columns = covariate_columns,
            categorical_covariates = categorical_covariates,
            cluster_settings_valid = cluster_settings_valid,
            docker_image = docker_image,
            memory_gb = adjustment_memory_gb,
            disk_gb = adjustment_disk_gb
    }

    call ScanNetwork as SignedScan {
        input:
            residuals = PrepareResiduals.residuals,
            network = "signed",
            block_size = correlation_block_size,
            correlation = correlation,
            max_p_outliers = max_p_outliers,
            fit_cutoff = fit_cutoff,
            docker_image = docker_image,
            cpu = scan_cpu,
            memory_gb = select_first([signed_scan_memory_gb, scan_memory_gb]),
            disk_gb = scan_disk_gb
    }

    call ScanNetwork as UnsignedScan {
        input:
            residuals = PrepareResiduals.residuals,
            network = "unsigned",
            block_size = correlation_block_size,
            correlation = correlation,
            max_p_outliers = max_p_outliers,
            fit_cutoff = fit_cutoff,
            docker_image = docker_image,
            cpu = scan_cpu,
            memory_gb = select_first([unsigned_scan_memory_gb, scan_memory_gb]),
            disk_gb = scan_disk_gb
    }

    call SummarizeScans {
        input:
            signed_table = SignedScan.scan_table,
            unsigned_table = UnsignedScan.scan_table,
            fit_cutoff = fit_cutoff,
            docker_image = docker_image,
            memory_gb = summary_memory_gb,
            disk_gb = summary_disk_gb
    }

    if (run_clustering) {
        call ClusterModules {
            input:
                residuals = PrepareResiduals.residuals,
                scan_table = SummarizeScans.combined_table,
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
        File residuals = PrepareResiduals.residuals
        File residualization_qc = PrepareResiduals.residualization_qc
        File signed_table = SignedScan.scan_table
        File unsigned_table = UnsignedScan.scan_table
        File combined_table = SummarizeScans.combined_table
        File power_recommendations = SummarizeScans.power_recommendations
        File soft_threshold_fit_plot = SummarizeScans.soft_threshold_fit_plot
        File connectivity_plot = SummarizeScans.connectivity_plot
        File? module_object = ClusterModules.module_object
        File? module_assignments = ClusterModules.module_assignments
        File? module_eigengenes = ClusterModules.module_eigengenes
    }
}

task PrepareResiduals {
    input {
        File methylation
        File covariates
        String donor_id_column
        Array[String]+ covariate_columns
        Array[String] categorical_covariates
        Boolean cluster_settings_valid = true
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
        if [[ '~{cluster_settings_valid}' != true ]]; then
            echo '[adjust] Set both cluster_network (signed or unsigned) and cluster_power (1 to 30).' >&2
            exit 1
        fi

        echo '[adjust] Fit covariates for each segment.'
        export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
        Rscript --vanilla /opt/wgcna/prepare_residuals.R \
            --methylation "$methylation" \
            --covariates "$covariates" \
            --donor-id-column '~{sub(donor_id_column, "'", "'\"'\"'")}' \
            --covariate-columns "~{write_lines(covariate_columns)}" \
            --categorical-columns "~{write_lines(categorical_covariates)}" \
            --block-size 500
        echo '[adjust] Saved residual matrix and covariate fit statistics.'
    >>>

    runtime {
        docker: docker_image
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_gb} HDD"
    }

    output {
        File residuals = "residuals.rds"
        File residualization_qc = "residualization_qc.tsv"
    }
}

task ScanNetwork {
    input {
        File residuals
        String network
        Int block_size
        String correlation
        Float max_p_outliers
        Float fit_cutoff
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

        network='~{sub(network, "'", "'\"'\"'")}'
        printf '[scan] Run native WGCNA for the %s network with one worker.\n' "$network"
        export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
        Rscript --vanilla /opt/wgcna/scan_connectivity.R \
            --residuals "$residuals" \
            --network "$network" \
            --block-size '~{block_size}' \
            --correlation '~{sub(correlation, "'", "'\"'\"'")}' \
            --max-p-outliers '~{max_p_outliers}' \
            --fit-cutoff '~{fit_cutoff}'
        printf '[scan] Saved the %s threshold table.\n' "$network"
    >>>

    runtime {
        docker: docker_image
        cpu: cpu
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_gb} HDD"
    }

    output {
        File scan_table = network + ".tsv"
    }
}

task SummarizeScans {
    input {
        File signed_table
        File unsigned_table
        Float fit_cutoff
        String docker_image
        Int memory_gb
        Int disk_gb
    }

    command <<<
        set -euo pipefail
        signed_table='~{sub("~{signed_table}", "'", "'\"'\"'")}'
        unsigned_table='~{sub("~{unsigned_table}", "'", "'\"'\"'")}'
        for input_file in "$signed_table" "$unsigned_table"; do
            if [[ "$input_file" == *://* || ! -f "$input_file" || ! -r "$input_file" ]]; then
                printf '[summary] Localization error. Cannot read local file %s\n' "$input_file" >&2
                exit 1
            fi
        done

        echo '[summary] Combine the signed and unsigned WGCNA threshold tables.'
        Rscript --vanilla /opt/wgcna/report_scan.R \
            --signed "$signed_table" \
            --unsigned "$unsigned_table" \
            --fit-cutoff '~{fit_cutoff}'
        echo '[summary] Saved the combined table, power recommendations, and diagnostic plots.'
    >>>

    runtime {
        docker: docker_image
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_gb} HDD"
    }

    output {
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
