version 1.0

workflow PhecodeXMethylationCV {
    input {
        File methylation_bed
        File covariates
        File phenotypes
        String phecode
        String docker_image

        String phenotype_encoding = "binary"
        String covariate_id_column = "sample_id"
        String phenotype_id_column = "person_id"
        String age_column = "age_at_cdr"
        String sex_column = "sex_at_birth"
        String? group_column
        Array[String] control_exclusion_phecodes = []

        Int folds = 5
        Int seed = 123
        Int max_segments = 50000
        Boolean report_age_bands = false
        Int bed_metadata_columns = 4
        Int cpu = 1
        Int memory_gib = 48
        Int disk_gb = 100
    }

    call RunPhecodeCV {
        input:
            methylation_bed = methylation_bed,
            covariates = covariates,
            phenotypes = phenotypes,
            phecode = phecode,
            docker_image = docker_image,
            phenotype_encoding = phenotype_encoding,
            covariate_id_column = covariate_id_column,
            phenotype_id_column = phenotype_id_column,
            age_column = age_column,
            sex_column = sex_column,
            group_column = group_column,
            control_exclusion_phecodes = control_exclusion_phecodes,
            folds = folds,
            seed = seed,
            max_segments = max_segments,
            report_age_bands = report_age_bands,
            bed_metadata_columns = bed_metadata_columns,
            cpu = cpu,
            memory_gib = memory_gib,
            disk_gb = disk_gb
    }

    output {
        File cohort_counts = RunPhecodeCV.cohort_counts
        File predictions = RunPhecodeCV.predictions
        File fold_metrics = RunPhecodeCV.fold_metrics
        File? age_band_metrics = RunPhecodeCV.age_band_metrics
        File summary_metrics = RunPhecodeCV.summary_metrics
        File region_coefficients = RunPhecodeCV.region_coefficients
        File run_parameters = RunPhecodeCV.run_parameters
    }
}

task RunPhecodeCV {
    input {
        File methylation_bed
        File covariates
        File phenotypes
        String phecode
        String docker_image

        String phenotype_encoding = "binary"
        String covariate_id_column = "sample_id"
        String phenotype_id_column = "person_id"
        String age_column = "age_at_cdr"
        String sex_column = "sex_at_birth"
        String? group_column
        Array[String] control_exclusion_phecodes = []

        Int folds = 5
        Int seed = 123
        Int max_segments = 50000
        Boolean report_age_bands = false
        Int bed_metadata_columns = 4
        Int cpu = 1
        Int memory_gib = 48
        Int disk_gb = 100
    }

    command <<<
        set -euo pipefail

        require_local_file() {
            case "$2" in
                *://*)
                    printf 'localization error: %s is still a cloud URI\n' "$1" >&2
                    exit 1
                    ;;
            esac
            if [[ ! -f "$2" || ! -r "$2" ]]; then
                printf 'localization error: cannot read %s as a local file\n' "$1" >&2
                exit 1
            fi
        }

        echo '[phecode-cv] Check localized input files.'
        bed='~{sub("~{methylation_bed}", "'", "'\"'\"'")}'
        cov='~{sub("~{covariates}", "'", "'\"'\"'")}'
        phen='~{sub("~{phenotypes}", "'", "'\"'\"'")}'
        require_local_file methylation_bed "$bed"
        require_local_file covariates "$cov"
        require_local_file phenotypes "$phen"

        args=(
            --bed "$bed"
            --covariates "$cov"
            --phenotypes "$phen"
            --phecode '~{sub(phecode, "'", "'\"'\"'")}'
            --phenotype-encoding '~{sub(phenotype_encoding, "'", "'\"'\"'")}'
            --covariate-id-column '~{sub(covariate_id_column, "'", "'\"'\"'")}'
            --phenotype-id-column '~{sub(phenotype_id_column, "'", "'\"'\"'")}'
            --age-column '~{sub(age_column, "'", "'\"'\"'")}'
            --sex-column '~{sub(sex_column, "'", "'\"'\"'")}'
            --folds ~{folds}
            --seed ~{seed}
            --max-segments ~{max_segments}
            --bed-metadata-columns ~{bed_metadata_columns}
            --threads ~{cpu}
        )
        if ~{if defined(group_column) then "true" else "false"}; then
            args+=(--group-column '~{sub(select_first([group_column, ""]), "'", "'\"'\"'")}')
        fi
        if (( ~{length(control_exclusion_phecodes)} > 0 )); then
            cp -- "~{write_lines(control_exclusion_phecodes)}" control_exclusions.txt
            args+=(--control-exclusions-file control_exclusions.txt)
        fi
        report_bands=~{if report_age_bands then "true" else "false"}
        if "$report_bands"; then
            args+=(--report-age-bands)
        fi

        echo '[phecode-cv] Start cross-validation.'
        Rscript /opt/phecode-cv/run_phecode_cv.R "${args[@]}"
        if "$report_bands" && [[ ! -f age_band_metrics.tsv ]]; then
            echo '[phecode-cv] Requested age-band metrics are missing.' >&2
            exit 1
        fi
        echo '[phecode-cv] Cross-validation complete.'
    >>>

    output {
        File cohort_counts = "cohort_counts.tsv"
        File predictions = "predictions.tsv"
        File fold_metrics = "fold_metrics.tsv"
        File? age_band_metrics = "age_band_metrics.tsv"
        File summary_metrics = "summary_metrics.tsv"
        File region_coefficients = "region_coefficients.tsv"
        File run_parameters = "run_parameters.tsv"
    }

    runtime {
        docker: docker_image
        cpu: cpu
        memory: "~{memory_gib} GiB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}
