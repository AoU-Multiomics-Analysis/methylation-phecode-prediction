version 1.0

workflow AncestryMethylationClock {
    input {
        File methylation_bed
        File covariates
        File? cell_fractions
        String docker_image
        String sample_id_column = "sample_id"
        String age_column = "age_at_cdr"
        String ancestry_column = "population"
        String? donor_column
        String cell_id_column = "donor_id"
        Array[String] ancestries = []
        Array[String] categorical_covariates = ["PacBioMethylationCaller", "sex_at_birth", "tech-GC"]
        Array[String]? numeric_covariates
        Boolean balance_training = false
        Float test_fraction = 0.20
        Int folds = 5
        Int seed = 123
        Int cpu = 2
        Int disk_gb = 150
        Float alpha = 0.5
        Int? max_segments
        Int bootstrap_reps = 1000
        Int prepare_memory_gib = 64
        Int train_memory_gib = 64
        Int validate_memory_gib = 32
    }

    call PrepareClockSplits {
        input:
            methylation_bed = methylation_bed,
            covariates = covariates,
            cell_fractions = cell_fractions,
            docker_image = docker_image,
            sample_id_column = sample_id_column,
            age_column = age_column,
            ancestry_column = ancestry_column,
            donor_column = donor_column,
            cell_id_column = cell_id_column,
            ancestries = ancestries,
            categorical_covariates = categorical_covariates,
            numeric_covariates = numeric_covariates,
            balance_training = balance_training,
            test_fraction = test_fraction,
            folds = folds,
            seed = seed,
            cpu = cpu,
            disk_gb = disk_gb,
            memory_gib = prepare_memory_gib
    }

    scatter (subset in PrepareClockSplits.training_sets) {
        call TrainAncestryClock {
            input:
                training_data = subset,
                docker_image = docker_image,
                alpha = alpha,
                max_segments = max_segments,
                cpu = cpu,
                memory_gib = train_memory_gib,
                disk_gb = disk_gb
        }
    }

    call ValidateAncestryClocks {
        input:
            heldout_data = PrepareClockSplits.heldout_data,
            models = TrainAncestryClock.model,
            docker_image = docker_image,
            bootstrap_reps = bootstrap_reps,
            seed = seed,
            cpu = cpu,
            memory_gib = validate_memory_gib,
            disk_gb = disk_gb
    }

    output {
        File cohort_counts = PrepareClockSplits.cohort_counts
        File exclusions = PrepareClockSplits.exclusions
        File assignments = PrepareClockSplits.assignments
        File run_parameters = PrepareClockSplits.run_parameters
        Array[File] models = TrainAncestryClock.model
        Array[File] region_coefficients = TrainAncestryClock.coefficients
        Array[File] tuning_curves = TrainAncestryClock.tuning_curve
        File predictions = ValidateAncestryClocks.predictions
        File metrics = ValidateAncestryClocks.metrics
        File clock_mae_matrix = ValidateAncestryClocks.clock_mae_matrix
        File clock_delta_matrix = ValidateAncestryClocks.clock_delta_matrix
    }
}

task PrepareClockSplits {
    input {
        File methylation_bed
        File covariates
        File? cell_fractions
        String docker_image
        String sample_id_column = "sample_id"
        String age_column = "age_at_cdr"
        String ancestry_column = "population"
        String? donor_column
        String cell_id_column = "donor_id"
        Array[String] ancestries = []
        Array[String] categorical_covariates = ["PacBioMethylationCaller", "sex_at_birth", "tech-GC"]
        Array[String]? numeric_covariates
        Boolean balance_training = false
        Float test_fraction = 0.20
        Int folds = 5
        Int seed = 123
        Int cpu = 2
        Int disk_gb = 150
        Int memory_gib = 64
    }

    command <<<
        set -euo pipefail
        require_local_file() {
            case "$2" in
                *://*) echo "localization error: $1 is still a cloud URI" >&2; exit 1 ;;
            esac
            if [[ ! -f "$2" || ! -r "$2" ]]; then
                echo "localization error: cannot read $1 as a local file" >&2
                exit 1
            fi
        }
        echo '[clock] Check cohort inputs.'
        bed='~{sub("~{methylation_bed}", "'", "'\"'\"'")}'
        cov='~{sub("~{covariates}", "'", "'\"'\"'")}'
        require_local_file methylation_bed "$bed"
        require_local_file covariates "$cov"
        args=(
            --bed "$bed" --covariates "$cov"
            --sample-id-column '~{sub(sample_id_column, "'", "'\"'\"'")}'
            --age-column '~{sub(age_column, "'", "'\"'\"'")}'
            --ancestry-column '~{sub(ancestry_column, "'", "'\"'\"'")}'
            --test-fraction ~{test_fraction} --folds ~{folds} --seed ~{seed}
            --threads ~{cpu}
        )
        if ~{if defined(cell_fractions) then "true" else "false"}; then
            cells='~{sub("~{cell_fractions}", "'", "'\"'\"'")}'
            require_local_file cell_fractions "$cells"
            args+=(--cell-fractions "$cells" --cell-id-column '~{sub(cell_id_column, "'", "'\"'\"'")}')
        fi
        if ~{if defined(donor_column) then "true" else "false"}; then
            args+=(--donor-column '~{sub(select_first([donor_column, ""]), "'", "'\"'\"'")}')
        fi
        if ~{if balance_training then "true" else "false"}; then
            args+=(--balance-training)
        fi
        if (( ~{length(ancestries)} > 0 )); then
            groups='~{sub("~{write_lines(ancestries)}", "'", "'\"'\"'")}'
            require_local_file ancestries "$groups"
            args+=(--ancestries-file "$groups")
        fi
        categories='~{sub("~{write_lines(categorical_covariates)}", "'", "'\"'\"'")}'
        require_local_file categorical_covariates "$categories"
        args+=(--categorical-file "$categories")
        if ~{if defined(numeric_covariates) then "true" else "false"}; then
            nums='~{sub("~{write_lines(select_first([numeric_covariates, []]))}", "'", "'\"'\"'")}'
            require_local_file numeric_covariates "$nums"
            args+=(--numeric-file "$nums")
        fi
        echo '[clock] Split by ancestry and write isolated training sets.'
        Rscript --vanilla /opt/phecode-cv/run_ancestry_clock.R prepare "${args[@]}"
        echo '[clock] Finished data preparation.'
    >>>

    output {
        Array[File] training_sets = glob("train_*.rds")
        File heldout_data = "heldout.rds"
        File cohort_counts = "cohort_counts.tsv"
        File exclusions = "exclusions.tsv"
        File assignments = "assignments.tsv"
        File run_parameters = "run_parameters.tsv"
    }

    runtime {
        docker: docker_image
        cpu: cpu
        memory: "~{memory_gib} GiB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}

task TrainAncestryClock {
    input {
        File training_data
        String docker_image
        Float alpha = 0.5
        Int? max_segments
        Int cpu = 2
        Int memory_gib = 64
        Int disk_gb = 150
    }

    command <<<
        set -euo pipefail
        require_local_file() {
            case "$2" in
                *://*) echo "localization error: $1 is still a cloud URI" >&2; exit 1 ;;
            esac
            if [[ ! -f "$2" || ! -r "$2" ]]; then
                echo "localization error: cannot read $1 as a local file" >&2
                exit 1
            fi
        }
        dataset='~{sub("~{training_data}", "'", "'\"'\"'")}'
        require_local_file training_data "$dataset"
        args=(--training-data "$dataset" --alpha ~{alpha} --threads ~{cpu})
        if ~{if defined(max_segments) then "true" else "false"}; then
            args+=(--max-segments ~{select_first([max_segments, 0])})
        fi
        echo '[clock] Tune lambda on the training folds and refit this clock.'
        Rscript --vanilla /opt/phecode-cv/run_ancestry_clock.R train "${args[@]}"
        echo '[clock] Finished training.'
    >>>

    output {
        File model = glob("model_*.rds")[0]
        File coefficients = glob("coefficients_*.tsv")[0]
        File tuning_curve = glob("tuning_*.tsv")[0]
    }

    runtime {
        docker: docker_image
        cpu: cpu
        memory: "~{memory_gib} GiB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}

task ValidateAncestryClocks {
    input {
        File heldout_data
        Array[File] models
        String docker_image
        Int bootstrap_reps = 1000
        Int seed = 123
        Int cpu = 2
        Int memory_gib = 32
        Int disk_gb = 150
    }

    command <<<
        set -euo pipefail
        require_local_file() {
            case "$2" in
                *://*) echo "localization error: $1 is still a cloud URI" >&2; exit 1 ;;
            esac
            if [[ ! -f "$2" || ! -r "$2" ]]; then
                echo "localization error: cannot read $1 as a local file" >&2
                exit 1
            fi
        }
        held='~{sub("~{heldout_data}", "'", "'\"'\"'")}'
        require_local_file heldout_data "$held"
        # Resolve the scattered File inputs only in this task's command.
        paths='~{sub("~{write_lines(models)}", "'", "'\"'\"'")}'
        require_local_file model_list "$paths"
        count=0
        while IFS= read -r model || [[ -n "$model" ]]; do
            require_local_file model "$model"
            count=$((count + 1))
        done < "$paths"
        if (( count != ~{length(models)} || count < 2 )); then
            echo 'localization error: expected one local model per ancestry' >&2
            exit 1
        fi
        echo '[clock] Score every frozen model in every held-out ancestry.'
        Rscript --vanilla /opt/phecode-cv/run_ancestry_clock.R validate \
            --heldout-data "$held" --models-file "$paths" \
            --bootstrap-reps ~{bootstrap_reps} --seed ~{seed} --threads ~{cpu}
        echo '[clock] Finished cross-ancestry comparison.'
    >>>

    output {
        File predictions = "predictions.tsv"
        File metrics = "metrics.tsv"
        File clock_mae_matrix = "clock_mae_matrix.tsv"
        File clock_delta_matrix = "clock_delta_matrix.tsv"
    }

    runtime {
        docker: docker_image
        cpu: cpu
        memory: "~{memory_gib} GiB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}
