version 1.0

import "WgcnaSoftThreshold.wdl" as threshold

workflow WgcnaModules {
    input {
        File residuals
        File scan_table
        String network
        Int power
        String docker_image
        String correlation = "pearson"
        Float max_p_outliers = 0.05
        Int max_block_size = 3000
        Int min_module_size = 30
        Float merge_cut_height = 0.25
        Int cpu = 8
        Int memory_gb = 32
        Int disk_gb = 100
    }

    call threshold.ClusterModules {
        input:
            residuals = residuals,
            scan_table = scan_table,
            network = network,
            power = power,
            correlation = correlation,
            max_p_outliers = max_p_outliers,
            max_block_size = max_block_size,
            min_module_size = min_module_size,
            merge_cut_height = merge_cut_height,
            docker_image = docker_image,
            cpu = cpu,
            memory_gb = memory_gb,
            disk_gb = disk_gb
    }

    output {
        File module_object = ClusterModules.module_object
        File module_assignments = ClusterModules.module_assignments
        File module_eigengenes = ClusterModules.module_eigengenes
    }
}
