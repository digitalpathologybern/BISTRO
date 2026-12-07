nextflow.enable.dsl = 2

// ============================================================================
// PREPROCESSING, NORMALIZATION, HVG SELECTION AND ANNOTATION PROCESSES
// HVG: highly variable gene. FOV: field of view.
// ============================================================================

// 1. Read the filtered.zarr and save a temporary .csv with the cellxgene expression
process readZarr {
    label 'python_process'

    input:
    path zarrFile
    val outputDir

    output:
    path "$outputDir/*_counts.csv"
    path "$outputDir/*_metadata.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_counts.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_metadata.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_counts.csv $outputDir/
        ln -s "\$PUB"/*_metadata.csv $outputDir/
        echo "Restored from published output"
    else
        python ${projectDir}/bin/save_expression_matrix.py $zarrFile $outputDir filtered
    fi
    """
}

// 1b. Assign FOV identifiers (centralized, runs once)
//     For CosMx: verifies native FOVs, computes FOV centers.
//     For Xenium/MERSCOPE: generates pseudo-FOVs via rasterization.
process assignFOV {
    label 'python_process'

    input:
    path metadataCSV
    val technology
    val outputDir

    output:
    path "$outputDir/*_metadata.csv"
    path "$outputDir/fov_info.json"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    def fovMapArg  = params.fovMap    ? "--fov_map '${params.fovMap}'"        : ''
    def fovTileArg = params.fovTileUm ? "--fov_tile_um '${params.fovTileUm}'" : ''
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_metadata.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/fov_info.json 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_metadata.csv $outputDir/
        ln -s "\$PUB"/fov_info.json $outputDir/
        echo "Restored from published output"
    else
        export PYTHONPATH=${projectDir}/utils:\${PYTHONPATH:-}
        python ${projectDir}/bin/preprocessing/assign_fov.py \\
            --metadata $metadataCSV \\
            --technology $technology \\
            --output_dir $outputDir ${fovMapArg} ${fovTileArg}
    fi
    """
}
// 2. Apply normalization methods
//// 2.1 Apply the SCTransform to the count data
process scTransformV2 {
    label 'r_process'

    input: 
    path countMatrix
    val outputDir

    output:
    path "$outputDir/*_scTransform.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_scTransform*.csv 1>/dev/null 2>&1; then
        for f in "\$PUB"/*_scTransform*.csv; do
            ln -s "\$f" $outputDir/
        done
        echo "Restored from published output"
    else
        Rscript ${projectDir}/bin/normalization/scTransform_norm.R $countMatrix $outputDir
    fi
    """
}

//// 2.2 Apply the Area Normalization to the count data
process areaNorm {
    label 'python_process'

    input: 
    path countMatrix
    path metadataMatrix
    val outputDir

    output:
    path "$outputDir/*_areaNorm.csv"
    path "$outputDir/*_areaSF.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_areaNorm.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_areaSF.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_areaNorm.csv $outputDir/
        ln -s "\$PUB"/*_areaSF.csv $outputDir/
        echo "Restored from published output"
    else
        python ${projectDir}/bin/normalization/area_norm.py $countMatrix $metadataMatrix $outputDir
    fi
    """
}

//// 2.3 Apply cpm normalization
process cpmNorm {
    label 'r_process'

    input: 
    path countMatrix
    val outputDir

    output:
    path "$outputDir/*_cpm.csv"
    path "$outputDir/*_cpmSF.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_cpm.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_cpmSF.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_cpm.csv $outputDir/
        ln -s "\$PUB"/*_cpmSF.csv $outputDir/
        echo "Restored from published output"
    else
        Rscript ${projectDir}/bin/normalization/ls_norm.R $countMatrix $outputDir 1000000
    fi
    """
}

//// 2.4. Apply cp10k normalization
process cp10kNorm {
    label 'r_process'

    input: 
    path countMatrix
    val outputDir

    output:
    path "$outputDir/*_cp10k.csv"
    path "$outputDir/*_cp10kSF.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_cp10k.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_cp10kSF.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_cp10k.csv $outputDir/
        ln -s "\$PUB"/*_cp10kSF.csv $outputDir/
        echo "Restored from published output"
    else
        Rscript ${projectDir}/bin/normalization/ls_norm.R $countMatrix $outputDir 10000
    fi
    """
}

//// 2.5. Apply cp100 normalization
process cp100Norm {
    label 'r_process'

    input: 
    path countMatrix
    val outputDir

    output:
    path "$outputDir/*_cp100.csv"
    path "$outputDir/*_cp100SF.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_cp100.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_cp100SF.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_cp100.csv $outputDir/
        ln -s "\$PUB"/*_cp100SF.csv $outputDir/
        echo "Restored from published output"
    else
        Rscript ${projectDir}/bin/normalization/ls_norm.R $countMatrix $outputDir 100
    fi
    """
}


//// 2.6 Apply tmm normalization
process tmmNorm {
    label 'r_process'

    input: 
    path countMatrix
    val outputDir

    output:
    path "$outputDir/*_tmm.csv"
    path "$outputDir/*_tmmSF.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_tmm.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_tmmSF.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_tmm.csv $outputDir/
        ln -s "\$PUB"/*_tmmSF.csv $outputDir/
        echo "Restored from published output"
    else
        Rscript ${projectDir}/bin/normalization/tmm_norm.R $countMatrix $outputDir
    fi
    """
}

//// 2.7 Apply scran normalization
process scranNorm {
    label 'r_process'

    input: 
    path countMatrix
    val outputDir

    output:
    path "$outputDir/*_scran.csv"
    path "$outputDir/*_scranSF.csv"


    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_scran.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_scranSF.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_scran.csv $outputDir/
        ln -s "\$PUB"/*_scranSF.csv $outputDir/
        echo "Restored from published output"
    else
        Rscript ${projectDir}/bin/normalization/scran_norm.R $countMatrix $outputDir
    fi
    """
}

//// 2.8 Apply deseq2 normalization
process deseq2Norm {
    label 'r_process'

    input: 
    path countMatrix
    val outputDir

    output:
    path "$outputDir/*_deseq2.csv"
    path "$outputDir/*_deseq2SF.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_deseq2.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_deseq2SF.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_deseq2.csv $outputDir/
        ln -s "\$PUB"/*_deseq2SF.csv $outputDir/
        echo "Restored from published output"
    else
        Rscript ${projectDir}/bin/normalization/deseq2_norm.R $countMatrix $outputDir
    fi
    """

}

//// 2.9 Apply SpaNorm normalization (logpac)
process spaNormLog {
    label 'r_process'


    input:
    path countMatrix
    path metadataMatrix
    val outputDir
    val separate_fovs
    val technology

    output:
    path "$outputDir/*_spanorm-logpac.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    export SPANORM_CHECKPOINT_DIR="${params.output_folder_path}/$outputDir"
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_spanorm-logpac.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_spanorm-logpac.csv $outputDir/
        echo "Restored from published output"
    else
        Rscript ${projectDir}/bin/normalization/spanorm.R $countMatrix $metadataMatrix $outputDir $separate_fovs $technology "logpac"
    fi
    """
}

//// 2.10 Apply SpaNorm normalization (pearson)
process spaNormPearson {
    label 'r_process'

    
    input:
    path countMatrix
    path metadataMatrix
    val outputDir
    val separate_fovs
    val technology

    output:
    path "$outputDir/*_spanorm-pearson.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    export SPANORM_CHECKPOINT_DIR="${params.output_folder_path}/$outputDir"
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_spanorm-pearson.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_spanorm-pearson.csv $outputDir/
        echo "Restored from published output"
    else
        Rscript ${projectDir}/bin/normalization/spanorm.R $countMatrix $metadataMatrix $outputDir $separate_fovs $technology "pearson"
    fi
    """
}

//// 2.11 Apply no normalization
process noneNorm {
    label 'r_process'

    input:
    path countMatrix
    val outputDir

    output:
    path "$outputDir/*_none.csv"
    path "$outputDir/*_noneSF.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_none.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_noneSF.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_none.csv $outputDir/
        ln -s "\$PUB"/*_noneSF.csv $outputDir/
        echo "Restored from published output"
    else
        Rscript ${projectDir}/bin/normalization/none_norm.R $countMatrix $outputDir
    fi
    """
}

// 4. Select the HVG for each normalization method
process hvg_selection {
    label 'python_process'

    input:
    path norm_csv
    val outputHVG

    output:
    path "$outputHVG/*.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    def base = norm_csv.getName().replaceAll('\\.csv$', '')
    """
    mkdir -p $outputHVG
    PUB="${params.output_folder_path}/$outputHVG"
    if [ "${params.restore_published}" = "true" ] && \\
       ls "\$PUB"/${base}_hvg.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/${base}_hvg.csv $outputHVG/
        echo "Restored ${base}_hvg from published output"
    else
        python ${projectDir}/bin/find_hvg.py --norm_counts_csv $norm_csv --output_csv $outputHVG
    fi
    """
}

// 5. Load all HVG CSV files and generate upset plots
process hvg_upset_plot {
    label 'python_process'

    input:
    path hvgCSVList
    val outputPlot
    val outputCSV

    output:
    path "$outputPlot/*.png"
    path "$outputCSV/top_*.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputPlot
    mkdir -p $outputCSV
    PUB_PLOT="${params.output_folder_path}/$outputPlot"
    PUB_CSV="${params.output_folder_path}/$outputCSV"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB_PLOT"/*.png 1>/dev/null 2>&1 && \
       ls "\$PUB_CSV"/*.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB_PLOT"/*.png $outputPlot/
        ln -s "\$PUB_CSV"/top_*.csv $outputCSV/
        echo "Restored from published output"
    else
        python ${projectDir}/bin/plotters/hvg_upset_plot.py --hvg_csv $hvgCSVList --top_fraction ${params.hvg_fractions} --output_plot $outputPlot --output_csv $outputCSV
    fi
    """
}

// 5c. Spatial niche identification (BANKSY), one task per normalization layer.
//     Runs AFTER the HVG selection, on the genes the layer selects at the
//     configured HVG threshold. For each mixing parameter lambda and Leiden
//     resolution of the grid it writes the niche label of every cell and the
//     diagnostics of the partition: the number of niches, the spatial
//     continuity (CHAOS) and, where region annotations are supplied and are
//     not themselves computational, the enrichment of the niches within the
//     regions and the NMI between niche and FOV within regions. The per-cell
//     region table is the same for every layer and is published by the task
//     of the raw-count layer.
//     The resources of a task are set here: a generic cpus, memory or time
//     setting of a dataset config does not replace them, a
//     withName: 'niche_identification' selector does (the sample configs of
//     the eleven largest slides request 8 CPUs that way).
process niche_identification {
    label 'python_process'
    cpus 4
    memory '64 GB'
    time '6h'

    input:
    path norm_csv
    path hvgMask
    path metadataMatrix
    val tissueAnnotation
    val heAlignmentPath
    val pixelSize
    val outputDir
    val datasetName

    output:
    path "$outputDir/*_niche_summary_*.csv"
    path "$outputDir/*_niche_labels_*.csv"
    path "$outputDir/*_niche_{enrichment,counts,fov_nmi,stability,seed_replicates,timing}_*.csv", optional: true
    path "$outputDir/*_cell_regions.csv", optional: true

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    def layer = norm_csv.getName().replaceAll('\\.csv$', '').split('_')[-1]
    def he_arg = heAlignmentPath ? "--he_alignment \"${heAlignmentPath}\"" : ""
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_niche_summary_${layer}.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_niche_labels_${layer}_lambda*.csv 1>/dev/null 2>&1; then
        for f in "\$PUB"/*_niche_*_${layer}.csv "\$PUB"/*_niche_*_${layer}_lambda*.csv; do
            if [ -e "\$f" ]; then ln -s "\$f" $outputDir/; fi
        done
        if [ "${layer}" = "none" ] && ls "\$PUB"/*_cell_regions.csv 1>/dev/null 2>&1; then
            ln -s "\$PUB"/*_cell_regions.csv $outputDir/
        fi
        echo "Restored ${layer} from published output"
    else
        export PYTHONPATH=${projectDir}/utils:\${PYTHONPATH:-}
        export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} MKL_NUM_THREADS=${task.cpus} NUMEXPR_NUM_THREADS=${task.cpus}
        python ${projectDir}/bin/evaluation/niche_identification.py \\
            --norm_csv $norm_csv --layer ${layer} \\
            --hvg_mask $hvgMask \\
            --metadata_csv $metadataMatrix \\
            --tissue_annotation "$tissueAnnotation" \\
            $he_arg \\
            --pixel_size $pixelSize \\
            --regions_are_computational ${params.regions_are_computational} \\
            --lambdas ${params.niche_lambdas} --resolutions ${params.niche_resolutions} \\
            --k_geom ${params.niche_k_geom} --n_pcs ${params.niche_n_pcs} --max_m ${params.niche_max_m} \\
            --nonspatial_baseline ${params.niche_nonspatial_baseline} \\
            --seed ${params.niche_seed} --seed_replicates ${params.niche_seed_replicates} \\
            --n_threads ${task.cpus} \\
            --output_dir $outputDir --dataset_name "$datasetName"
        if [ "${layer}" != "none" ]; then rm -f $outputDir/*_cell_regions.csv; fi
    fi
    """
}

// 5d. Pairwise ARI between the niche partitions of the layers, per setting of
//     the grid, and the mean ARI of each layer against the others. Runs once,
//     AFTER every layer of niche_identification.
process niche_pairwise_ari {
    label 'python_process'
    cpus 1
    memory '8 GB'
    time '1h'

    input:
    path nicheLabels
    val outputDir
    val datasetName

    output:
    path "$outputDir/*_niche_pairwise_ari_*.csv"
    path "$outputDir/*_niche_mean_ari.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_niche_pairwise_ari_*.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_niche_mean_ari.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*_niche_pairwise_ari_*.csv "\$PUB"/*_niche_mean_ari.csv $outputDir/
        echo "Restored from published output"
    else
        export PYTHONPATH=${projectDir}/utils:\${PYTHONPATH:-}
        python ${projectDir}/bin/evaluation/niche_identification.py --pairwise \\
            --labels_dir . --output_dir $outputDir --dataset_name "$datasetName"
    fi
    """
}

// 6. Create a pathway analysis based on the HVG
process pathway_analysis_hvg {
    label 'r_process'

    input:
    path topHVGCSV
    val outputPlot
    val outputPathway

    output:
    path "$outputPlot/pathway/*.png"
    path "$outputPathway/*.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    module load CMake
    mkdir -p $outputPlot
    mkdir -p $outputPlot/pathway
    mkdir -p $outputPathway
    Rscript ${projectDir}/bin/plotters/pathway_analysis_HVG.R $topHVGCSV $outputPlot/pathway $outputPathway
    """
}

// 7. Generate a GSVA analysis based on the HVG for each norm method
process gsva_analysis {
    label 'r_process'

    input:
    path topHVGCSV
    path expressionMatricesCSV
    val outputPlot

    output:
    path "$outputPlot/gsva/*.png"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputPlot
    mkdir -p $outputPlot/gsva
    Rscript ${projectDir}/bin/plotters/gsva_plot.R $topHVGCSV $outputPlot/gsva $expressionMatricesCSV
    """
}

// 8a. List the control features of the store's raw table (tables['table'],
//     optional). The annotation counts the negative ones to turn
//     total_counts_Negative into a per-cell mean. Only the var table is read,
//     so the task is small whatever the dataset: its resources are set here,
//     where they take precedence over the generic settings of a dataset config.
process control_features {
    label 'python_process'
    cpus 1
    memory '4 GB'
    time '1h'

    input:
    path zarrFile
    val outputDir

    output:
    path "$outputDir/control_features.tsv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    python ${projectDir}/bin/annotation/list_control_features.py $zarrFile $outputDir/control_features.tsv
    """
}

// 8b. Run single cell annotation using InSituType
//     The per-cell mean negative-control count is total_counts_Negative
//     divided by the panel's number of negative-control features:
//     params.negative_features, checked against the control features of the
//     store, or their count when the parameter is unset. A dataset without
//     negative-control counts stops here unless params.allow_no_background
//     is set. Each fraction writes <fraction>_HVG_insitutype_inputs.tsv (the
//     divisor, the background and the reference of every call) beside its
//     annotations; a fraction restored from published output writes none.
process insitutype_annotation {
    label 'r_process'

    input:
    path referenceAtlas
    path countMatrix
    path normMatrices
    path metadataMatrix
    path hvgCSV
    path controlFeatures
    val outputDir

    output:
    path "$outputDir/*.csv"
    path "$outputDir/*_HVG_insitutype_inputs.tsv", optional: true

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    def negativeFeatures = params.negative_features.toString().trim()
    def negativeFeaturesArg = negativeFeatures ? "--negative_features ${negativeFeatures}" : ''
    def noBackgroundArg = params.allow_no_background.toString().toBoolean() ? '--allow_no_background' : ''
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    FRAC=\$(echo $hvgCSV | grep -oP 'top_\\K[0-9.]+')
    if [ "${params.restore_published}" = "true" ] && \
       [ -n "\$FRAC" ] && \
       ls "\$PUB"/\${FRAC}_HVG_*_annotation.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/\${FRAC}_HVG_*_annotation.csv $outputDir/
        echo "Restored fraction \$FRAC from published output"
    else
        Rscript ${projectDir}/bin/annotation/run_insitutype.R $referenceAtlas $countMatrix $metadataMatrix $hvgCSV $outputDir $normMatrices \\
            --control_features $controlFeatures --dataset "${params.datasetName}" ${negativeFeaturesArg} ${noBackgroundArg}
    fi
    """
}

process cell_type_to_colormap {
    label 'r_process'

    input:
    path cellTypeCSV
    val color_list

    output:
    path "color_palette.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    Rscript ${projectDir}/bin/plotters/create_colormap.R $color_list $cellTypeCSV
    """
}


// ============================================================================
// EVALUATION AND REPORT PROCESSES
// ============================================================================

// 10. FOV Batch Effect Evaluation
//     Runs AFTER all normalizations are complete.
//     Assigns each normalization layer to its response class, fits OLS and
//     MELM on the fitted classes, and outputs the summary CSV (one row per
//     layer, with response_class and fit_status), the per-FOV random
//     intercepts and the model pickle (light by default).
//     Per-layer checkpoints live in the published folder and are reused only
//     when their code_version matches the running code. To recompute the
//     step on new code, move the published evaluation/batch_effect/ folder
//     aside and set restore_published = false (docs/usage.md, Resuming).
//     With a non-empty fovSignalArgs (the per-FOV quality-control signal
//     diagnostic, resolved in the workflow body) the step also fits each
//     configured signal and writes the signal tables to the same folder.
process batch_effect_evaluation {
    label 'python_process'

    input:
    path zarrFile
    val nextflowOutputPath
    val technology
    val tissueAnnotation
    val outputDir
    val datasetName
    path enrichedMetadata
    val heAlignmentPath
    val pixelSize
    path _normDone
    val fovSignalArgs

    output:
    path "$outputDir/*_batch_effect_summary.csv"
    path "$outputDir/*_random_intercepts.csv"
    path "$outputDir/*_batch_effect_models.pkl"
    path "$outputDir/*_fov_summary.csv"
    path "$outputDir/*_tissue_ls.csv", optional: true
    path "$outputDir/*_drift_comparison.csv", optional: true
    path "$outputDir/*_drift_intercepts.csv", optional: true
    path "$outputDir/*_fov_centers_*.csv", optional: true
    path "$outputDir/*_cell_overview.csv", optional: true
    path "$outputDir/*_fov_signals.csv", optional: true
    path "$outputDir/*_signal_drift_summary.csv", optional: true
    path "$outputDir/*_signal_intercepts.csv", optional: true

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    def he_arg = heAlignmentPath ? "--he_alignment \"${heAlignmentPath}\"" : ""
    def signals_on = fovSignalArgs ? 'true' : 'false'
    def vc_arg = params.vc_column ? "--vc_column ${params.vc_column}" : ""
    def fe_arg = params.fixed_effect_column ? "--fixed_effect_column ${params.fixed_effect_column}" : ""
    def order_arg = params.fovOrderPath ? "--fov_order \"${params.fovOrderPath}\"" : ""
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_batch_effect_summary.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_random_intercepts.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_batch_effect_models.pkl 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_fov_summary.csv 1>/dev/null 2>&1 && \
       { [ "${signals_on}" = "false" ] || ls "\$PUB"/*_signal_drift_summary.csv 1>/dev/null 2>&1; }; then
        ln -s "\$PUB"/*.csv $outputDir/ 2>/dev/null
        ln -s "\$PUB"/*.pkl $outputDir/ 2>/dev/null
        if [ "${signals_on}" = "false" ]; then
            rm -f $outputDir/*_fov_signals.csv $outputDir/*_signal_drift_summary.csv $outputDir/*_signal_intercepts.csv
        fi
        echo "Restored from published output"
    else
        export PYTHONPATH=${projectDir}/utils:\${PYTHONPATH:-}
        # One BLAS thread per process: the bootstrap runs task.cpus workers,
        # and an unpinned BLAS opens a full thread pool in each of them.
        export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
        python ${projectDir}/bin/evaluation/batch_effect.py \\
            --zarr $zarrFile \\
            --nextflow_output "$nextflowOutputPath" \\
            --technology $technology \\
            --tissue_annotation "$tissueAnnotation" \\
            --output_dir $outputDir \\
            --dataset_name "$datasetName" \\
            --metadata $enrichedMetadata \\
            --pixel_size $pixelSize \\
            --n_boot_ci ${params.n_boot_ci} \\
            --checkpoint_dir "${params.output_folder_path}/$outputDir/checkpoints" \\
            $he_arg \\
            $vc_arg \\
            $fe_arg \\
            $order_arg \\
            $fovSignalArgs \\
            --n_jobs ${task.cpus} \\
            --ci_scheme cluster \\
            --use_log
    fi
    """
}

// 11. Transformation / Variance Stabilization Analysis
//     Runs AFTER all normalizations are complete.
//     Applies transformations, computes mean-variance, PCA, binned CV,
//     PC1 correlation for each normalization-transformation combination.
process transformation_analysis {
    label 'python_process'

    input:
    path zarrFile
    val nextflowOutputPath
    val outputDir
    val datasetName
    val technology
    path _normDone       // dummy input to enforce ordering after normalization

    output:
    path "$outputDir/*_mean_variance_stats.csv"
    path "$outputDir/*_transformation_summary.csv"
    path "$outputDir/*_pc1_correlation.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_mean_variance_stats.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_transformation_summary.csv 1>/dev/null 2>&1 && \
       ls "\$PUB"/*_pc1_correlation.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*.csv $outputDir/
        echo "Restored from published output"
    else
        export PYTHONPATH=${projectDir}/utils:\${PYTHONPATH:-}
        python ${projectDir}/bin/evaluation/transformation_analysis.py \\
            --zarr "$zarrFile" \\
            --nextflow_output "$nextflowOutputPath" \\
            --output_dir "$outputDir" \\
            --dataset_name "$datasetName" \\
            --technology "$technology" \\
            --pseudocounts 0.01 0.1 0.5 1 10 \\
            --alpha 0.05 \\
            --theta 100 \\
            --checkpoint_dir "${params.output_folder_path}/$outputDir/checkpoints"
    fi
    """
}

// 12. HVG Selection Benchmark
//     Runs PER LAYER after HVG selection is complete.
//     Evaluates clustering stability, HVG vs random, spatial coherence, AUROC.
//     Parallelized across layers by Nextflow.
process hvg_benchmark {
    label 'python_process'

    input:
    path zarrFile
    val nextflowOutputPath
    val technology
    val datasetName
    val layerName
    val hvgFraction
    val outputDir
    path referenceAnnotation
    path _hvgDone

    output:
    path "$outputDir/checkpoints/*.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir/checkpoints
    PUB="${params.output_folder_path}/$outputDir"
    FRAC=\$(printf "%.2f" ${hvgFraction})
    # A published checkpoint is restored only when it holds a Phase 4 result:
    # an n_clusters column and no error column.
    CKPT="\$PUB"/checkpoints/${layerName}_\${FRAC}.csv
    HDR=",\$(head -1 "\$CKPT" 2>/dev/null | tr -d '\\r' || true),"
    if [ "${params.restore_published}" = "true" ] && [ -s "\$CKPT" ] && \
       [[ "\$HDR" == *,n_clusters,* ]] && [[ "\$HDR" != *,error,* ]]; then
        ln -s "\$CKPT" $outputDir/checkpoints/
        echo "Restored ${layerName}_\${FRAC} from published output"
    else
        export PYTHONPATH=${projectDir}/utils:\${PYTHONPATH:-}
        # Per-task node-local numba cache: avoids the "no locator available"
        # race when many concurrent tasks share ~/.cache/numba on the cluster FS.
        export NUMBA_CACHE_DIR="\${TMPDIR:-/tmp}/numba_cache_\${SLURM_JOB_ID:-\$\$}"
        mkdir -p "\$NUMBA_CACHE_DIR"
        python ${projectDir}/bin/evaluation/hvg_benchmark.py \\
            --zarr $zarrFile \\
            --nextflow_output "$nextflowOutputPath" \\
            --technology $technology \\
            --dataset_name "$datasetName" \\
            --layer $layerName \\
            --output_dir $outputDir \\
            --checkpoint_dir "${params.output_folder_path}/${params.outputEval}/hvg_benchmark" \\
            --n_bootstrap ${params.hvg_n_bootstrap} \\
            --subsample_frac ${params.hvg_subsample_frac} \\
            --n_random_repeats ${params.hvg_n_random_repeats} \\
            --k_neighbors ${params.hvg_k_neighbors} \\
            --resolution ${params.hvg_resolution} \\
            --seed ${params.hvg_seed} \\
            --hvg_fractions $hvgFraction \\
            --reference_annotation $referenceAnnotation \\
            --n_bootstrap_phase3 ${params.hvg_n_bootstrap} \\
            --n_jobs ${task.cpus}
    fi
    """
}

// 12b. Goal metrics: Phase 4 of the HVG benchmark alone, the spatial
//      coherence and the marker AUROC (area under the receiver operating
//      characteristic curve) of each normalization layer, for the report
//      section "Normalization by analysis goal". One task per layer, at the
//      configured HVG threshold only. Runs when the HVG benchmark is skipped
//      and skip_goal_metrics = false (the benchmark computes the same metrics
//      when it runs), with the subsample, clustering, seeds and reference
//      labels of the benchmark. The rows have the layout of the benchmark
//      checkpoints, with the columns of Phases 2a and 3 empty.
process goal_metrics {
    label 'python_process'

    input:
    path zarrFile
    val nextflowOutputPath
    val technology
    val datasetName
    val layerName
    val hvgFraction
    val outputDir
    path referenceAnnotation
    path _hvgDone

    output:
    path "$outputDir/checkpoints/*.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir/checkpoints
    PUB="${params.output_folder_path}/$outputDir"
    FRAC=\$(printf "%.2f" ${hvgFraction})
    # A published checkpoint is restored only when it holds a Phase 4 result:
    # an n_clusters column and no error column.
    CKPT="\$PUB"/checkpoints/${layerName}_\${FRAC}.csv
    HDR=",\$(head -1 "\$CKPT" 2>/dev/null | tr -d '\\r' || true),"
    if [ "${params.restore_published}" = "true" ] && [ -s "\$CKPT" ] && \
       [[ "\$HDR" == *,n_clusters,* ]] && [[ "\$HDR" != *,error,* ]]; then
        ln -s "\$CKPT" $outputDir/checkpoints/
        echo "Restored ${layerName}_\${FRAC} from published output"
    else
        export PYTHONPATH=${projectDir}/utils:\${PYTHONPATH:-}
        # Per-task node-local numba cache, as in hvg_benchmark
        export NUMBA_CACHE_DIR="\${TMPDIR:-/tmp}/numba_cache_\${SLURM_JOB_ID:-\$\$}"
        mkdir -p "\$NUMBA_CACHE_DIR"
        python ${projectDir}/bin/evaluation/hvg_benchmark.py \\
            --phases 4 \\
            --zarr $zarrFile \\
            --nextflow_output "$nextflowOutputPath" \\
            --technology $technology \\
            --dataset_name "$datasetName" \\
            --layer $layerName \\
            --output_dir $outputDir \\
            --checkpoint_dir "${params.output_folder_path}/${params.outputEval}/goal_metrics" \\
            --subsample_frac ${params.hvg_subsample_frac} \\
            --k_neighbors ${params.hvg_k_neighbors} \\
            --resolution ${params.hvg_resolution} \\
            --seed ${params.hvg_seed} \\
            --hvg_fractions $hvgFraction \\
            --reference_annotation $referenceAnnotation \\
            --n_jobs ${task.cpus}
    fi
    """
}

// 13. Cell Type Annotation Agreement
//     Runs AFTER InSituType annotation is complete.
//     Computes pairwise ARI between normalization methods.
process annotation_agreement {
    label 'python_process'

    input:
    val annotationDir
    val hvgThreshold
    val outputDir
    val datasetName
    path _annoDone       // dummy input to enforce ordering after annotation

    output:
    path "$outputDir/*_pairwise_ari_*.csv"

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    """
    mkdir -p $outputDir
    PUB="${params.output_folder_path}/$outputDir"
    if [ "${params.restore_published}" = "true" ] && \
       ls "\$PUB"/*_pairwise_ari_*.csv 1>/dev/null 2>&1; then
        ln -s "\$PUB"/*.csv $outputDir/
        echo "Restored from published output"
    else
        export PYTHONPATH=${projectDir}/utils:\${PYTHONPATH:-}
        python ${projectDir}/bin/evaluation/annotation_agreement.py \\
            --annotation_dir "$annotationDir" \\
            --hvg_threshold $hvgThreshold \\
            --output_dir "$outputDir" \\
            --dataset_name $datasetName
    fi
    """
}

// 14. Generate HTML Report
//     Runs LAST, for every configuration: the inputs of a stage this run
//     skipped arrive as empty lists, and the skip flags and the resolved
//     lists (normalization layers, HVG fractions, annotation fractions) are
//     passed on, so that the generator writes stages_computed.json beside the
//     report and marks the sections and decision blocks of a skipped stage as
//     not computed instead of reading files that another configuration may
//     have left in the run folder. Collects all CSVs and produces a
//     self-contained HTML report that opens with the decision summary, also
//     written to decision_summary.csv beside the report. The pathway tables
//     live beside the evaluation tree, so their folder is passed explicitly;
//     their files are also an input of the process, so that the report never
//     starts before the pathway step has finished (without the HVG benchmark,
//     nothing else would hold it). skipGoalMetrics is 'false' only when the
//     goal metrics ran in this run (evaluation/goal_metrics/); when the HVG
//     benchmark runs, the same metrics are in its own checkpoints.
process generate_report {
    label 'python_process'

    input:
    val resultsDir
    val datasetName
    val outputHtml
    val skipHvgBench
    val skipAnnotation
    val skipPathway
    val skipBatchEffect
    val skipNiche
    val skipGoalMetrics
    val fovSignalsFlag
    val reportHvgThreshold
    val normalizations
    val hvgFractions
    val annotationFractions
    path _batchDone
    path _transDone
    path _hvgBenchDone
    path _ariDone
    path _pathwayDone
    path _nicheDone
    path _goalMetricsDone

    output:
    path "$outputHtml"
    path "decision_summary.csv", optional: true
    path "stages_computed.json", optional: true

    publishDir "${params.output_folder_path}", mode: 'copy'

    script:
    def refArg = params.benchmarkReference ? "--reference '${params.benchmarkReference}'" : ''
    """
    export PYTHONPATH=${projectDir}/utils:\${PYTHONPATH:-}
    python ${projectDir}/bin/report/generate_report.py \\
        --results_dir "$resultsDir" \\
        --dataset_name "$datasetName" \\
        --output_html $outputHtml \\
        --pathway_dir "${params.output_folder_path}/${params.outputPathway}" \\
        --skip_hvg_bench $skipHvgBench \\
        --skip_annotation $skipAnnotation \\
        --skip_pathway $skipPathway \\
        --skip_batch_effect $skipBatchEffect \\
        --skip_niche $skipNiche \\
        --skip_goal_metrics $skipGoalMetrics \\
        --fov_signals $fovSignalsFlag \\
        --hvg_threshold $reportHvgThreshold \\
        --normalizations "$normalizations" \\
        --hvg_fractions "$hvgFractions" \\
        --annotation_fractions "$annotationFractions" \\
        $refArg
    """
}


// ============================================================================
// WORKFLOW
// ============================================================================
params.restore_published = params.containsKey('restore_published') ? params.restore_published : true
// Optional per-cell native FOV map; empty means rasterise.
params.fovMap = params.containsKey('fovMap') ? params.fovMap : ''
// Optional rasterisation pitch, 'width,height' in um.
params.fovTileUm = params.containsKey('fovTileUm') ? params.fovTileUm : ''

// Optional: an external reference annotation for the HVG benchmark. Declared
// here so configs that omit it do not trigger Nextflow's "access to undefined
// parameter" warning; see the validation at the top of the workflow body.
params.referenceAnnotation = params.containsKey('referenceAnnotation') ? params.referenceAnnotation : ''

// Optional: the benchmark reference table the report's decision summary
// positions this dataset against. Empty means the newest
// reference/benchmark_reference_<date>.csv shipped with the pipeline.
params.benchmarkReference = params.containsKey('benchmarkReference') ? params.benchmarkReference : ''

// Normalization layers to compute, as a space-separated list of names (the
// suffixes of the norm/ files). Every downstream step (HVG selection, the
// benchmark, the annotation, the evaluations) follows the layers actually
// produced. 'none' is mandatory: the annotation reference and the raw-count
// rows of the decision summary depend on it. A name that is not implemented
// is reported with a warning and skipped (the list of implemented layers is
// NORMALIZATIONS_AVAILABLE at the top of the workflow; keep both in step).
params.normalizations = params.containsKey('normalizations') ? params.normalizations
    : 'none cpm cp10k cp100 tmm scran deseq2 areaNorm scTransform spanorm-logpac spanorm-pearson'

// HVG fractions at which cell-type annotation and the pathway analysis run: a
// space-separated subset of hvg_fractions that contains hvgThreshold, or one
// of the sentinels 'threshold' (hvgThreshold only, the default and the
// setting of the diagnose profile) and 'all' (every fraction of
// hvg_fractions, the full profile). The sentinels exist because a profile of
// nextflow.config is applied before the -c config files and cannot read their
// hvg_fractions or hvgThreshold. When the HVG benchmark runs without a
// referenceAnnotation, 1.0 is added automatically: its reference labels are
// the annotation of the none layer at 1.0; so it is when the goal metrics run
// (skip_goal_metrics = false with the benchmark skipped), for the same
// reason. HVG selection itself and the UpSet plot keep hvg_fractions.
params.annotation_fractions = params.containsKey('annotation_fractions') ? params.annotation_fractions : 'threshold'

// Number of negative-control features of the panel (probes or blank barcodes)
// that were summed into total_counts_Negative. The annotation divides the
// total by it to give InSituType the per-cell mean negative-control count.
// Unset, the number is counted from the control features of the store's raw
// table (tables['table']); when both are available they must agree, and when
// neither is, the annotation stops.
params.negative_features = params.containsKey('negative_features') ? params.negative_features : ''

// Annotate a dataset that has no negative-control counts (no
// total_counts_Negative column, or zero in every cell) without a background
// term, with InSituType's floor. Unset, such a dataset stops the annotation.
params.allow_no_background = params.containsKey('allow_no_background') ? params.allow_no_background : false

// Toggle defaults, so that a config that omits them does not trigger the
// "access to undefined parameter" warning. The profiles of nextflow.config
// set skip_hvg_bench (diagnose: true, full: false).
params.skip_annotation = params.containsKey('skip_annotation') ? params.skip_annotation : false
params.skip_pathway    = params.containsKey('skip_pathway')    ? params.skip_pathway    : false
params.skip_hvg_bench  = params.containsKey('skip_hvg_bench')  ? params.skip_hvg_bench  : false
// skip_batch_effect = true leaves the batch-effect evaluation out of the run
// (default false). The report then marks that stage, its section and the
// decision blocks that depend on it as skipped by configuration, and reads
// no batch-effect file an earlier configuration left in the run folder.
params.skip_batch_effect = params.containsKey('skip_batch_effect') ? params.skip_batch_effect : false
// skip_goal_metrics = false computes the goal metrics, the spatial coherence
// and the marker AUROC (area under the receiver operating characteristic
// curve) of each normalization layer at hvgThreshold, when the HVG benchmark
// is skipped: Phase 4 of bin/evaluation/hvg_benchmark.py alone, for the report
// section "Normalization by analysis goal". Default true (off); the profile
// diagnose sets it. When the benchmark runs, it computes these metrics itself
// and the step does not run.
params.skip_goal_metrics = params.containsKey('skip_goal_metrics') ? params.skip_goal_metrics : true
// Optional FOV order file of the batch-effect evaluation (CSV with the columns
// fov and order); empty: the FOV index is the rank of the FOV identifier.
params.fovOrderPath = params.containsKey('fovOrderPath') ? params.fovOrderPath : ''
// Optional design columns of the batch-effect model (obs column the FOVs are
// nested in; obs column used as the fixed effect); empty: not used.
params.vc_column           = params.containsKey('vc_column')           ? params.vc_column           : ''
params.fixed_effect_column = params.containsKey('fixed_effect_column') ? params.fixed_effect_column : ''

// Spatial niche identification (BANKSY) on every normalization layer, after
// the HVG selection. The profiles of nextflow.config set skip_niche (diagnose:
// true, full: false). The grid: the mixing parameters lambda and the Leiden
// resolutions, as comma-separated lists; lambda 0 (the own expression alone)
// is added with niche_nonspatial_baseline. niche_seed_replicates further
// Leiden seeds are run per setting on the same graph. Set
// regions_are_computational = true when the tissue annotation is itself
// computational (BANKSY-derived or vendor-computed labels): the enrichment
// of the niches within the regions and the region-conditioned NMI with the
// FOV are then not computed.
params.skip_niche                = params.containsKey('skip_niche')                ? params.skip_niche                : false
params.niche_lambdas             = params.containsKey('niche_lambdas')             ? params.niche_lambdas             : '0.2,0.8'
params.niche_resolutions         = params.containsKey('niche_resolutions')         ? params.niche_resolutions         : '0.5,0.8,1.0'
params.niche_k_geom              = params.containsKey('niche_k_geom')              ? params.niche_k_geom              : 15
params.niche_n_pcs               = params.containsKey('niche_n_pcs')               ? params.niche_n_pcs               : 20
params.niche_max_m               = params.containsKey('niche_max_m')               ? params.niche_max_m               : 1
params.niche_nonspatial_baseline = params.containsKey('niche_nonspatial_baseline') ? params.niche_nonspatial_baseline : true
params.niche_seed                = params.containsKey('niche_seed')                ? params.niche_seed                : 1234
params.niche_seed_replicates     = params.containsKey('niche_seed_replicates')     ? params.niche_seed_replicates     : 1
params.regions_are_computational = params.containsKey('regions_are_computational') ? params.regions_are_computational : false

// Per-FOV quality-control signal diagnostic of the batch-effect evaluation:
// off unless fovSignals.enabled = true, and honoured under -profile full only
// (see the workflow body). A config sets only the keys it changes; the others
// take their defaults there: the standardized columns for the probe counts
// and the area, no default for the intensity columns, the transcript table
// and the unassigned-fraction column.
params.fovSignals = params.containsKey('fovSignals') ? params.fovSignals : [enabled: false]

workflow {

    // ---- Parameters ----
    outputNorm      = params.outputNorm
    outputPlots     = params.outputPlots
    outputTrans     = params.outputTrans
    outputHVG       = params.outputHVG
    outputDims      = params.outputDims
    outputAnno      = params.outputAnno
    outputPathway   = params.outputPathway
    temporary       = params.temporary
    color_list      = params.color_list
    zarrFile        = file(params.zarrFile)
    separate_fovs   = params.separate_fovs
    technology      = params.technology
    heAlignmentPath = params.heAlignmentPath
    pixelSize       = params.pixelSize

    // ---- Parameters (evaluation) ----
    outputEval          = params.outputEval
    tissueAnnotation    = params.tissueAnnotation
    datasetName         = params.datasetName
    nextflowOutputPath  = params.output_folder_path
    hvgThreshold        = params.hvgThreshold ?: '0.75'

    // ---- Toggle flags ----
    skip_annotation   = params.skip_annotation ?: false
    skip_pathway      = params.skip_pathway ?: false
    skip_hvg_bench    = params.skip_hvg_bench ?: false
    skip_batch_effect = params.skip_batch_effect ?: false
    skip_niche        = params.skip_niche ?: false
    skip_goal_metrics = params.skip_goal_metrics.toString().toBoolean()
    // The goal metrics run only without the HVG benchmark, which computes
    // the same metrics on its own.
    run_goal_metrics  = skip_hvg_bench && !skip_goal_metrics
    if (!skip_goal_metrics && !skip_hvg_bench) {
        log.info "skip_goal_metrics = false: the HVG benchmark runs and computes the goal metrics " +
                 "(spatial coherence, marker AUROC) itself; the goal_metrics step does not run"
    }

    // ---- Per-FOV quality-control signal diagnostic ----
    // Part of the full configuration only. The profile in use cannot be
    // overridden by a config file, so the diagnostic is tied to it here: a
    // run that enables it under another profile is told so and goes on
    // without it. signalArgs stays empty when the diagnostic does not run.
    signalSettings = [
        enabled                 : false,
        negativeColumn          : 'total_counts_Negative',
        systemColumn            : 'total_counts_System',
        areaColumn              : 'area_um2',
        intensityColumns        : [],
        transcriptFile          : '',
        transcriptFovColumn     : '',
        transcriptCellColumn    : '',
        unassignedFractionColumn: '',
    ] + (params.fovSignals as Map)
    fov_signals    = signalSettings.enabled.toString().toBoolean()
    if (fov_signals && !workflow.profile.tokenize(',').contains('full')) {
        log.warn "params.fovSignals.enabled = true is honoured only with -profile full (the per-FOV signal " +
                 "diagnostic belongs to the full configuration); skipped under profile '${workflow.profile}'."
        fov_signals = false
    }
    if (fov_signals && skip_batch_effect) {
        log.warn "params.fovSignals.enabled = true has no effect with skip_batch_effect = true: the per-FOV " +
                 "signal diagnostic is part of the batch-effect evaluation; skipped."
        fov_signals = false
    }
    signalArgs = ''
    if (fov_signals) {
        signalIntensity = (signalSettings.intensityColumns instanceof Collection)
            ? signalSettings.intensityColumns.join(',') : signalSettings.intensityColumns.toString()
        signalArgs = "--fov_signals" +
            " --negative_column '${signalSettings.negativeColumn}'" +
            " --system_column '${signalSettings.systemColumn}'" +
            " --area_column '${signalSettings.areaColumn}'" +
            " --intensity_columns '${signalIntensity}'" +
            " --transcript_file '${signalSettings.transcriptFile}'" +
            " --transcript_fov_column '${signalSettings.transcriptFovColumn}'" +
            " --transcript_cell_column '${signalSettings.transcriptCellColumn}'" +
            " --unassigned_fraction_column '${signalSettings.unassignedFractionColumn}'"
        log.info "Per-FOV signal diagnostic: on"
    }

    // ---- Reference annotation for the HVG benchmark (its marker-gene AUROC,
    //      phase 4b of bin/evaluation/hvg_benchmark.py) ----
    // hvg_benchmark needs a set of reference cell-type labels. By default these
    // come from the InSituType run on the "none" normalization at 100% HVG,
    // which only exists when the annotation step runs. Setting
    // params.referenceAnnotation overrides that and lets an external annotation
    // CSV be used instead -- required when skip_annotation = true.
    referenceAnnotation = params.referenceAnnotation ?: ''

    // Validate up front, before any process is scheduled, so a misconfigured
    // run fails immediately rather than after the normalizations have finished.
    if (!skip_hvg_bench) {
        if (referenceAnnotation) {
            if (!file(referenceAnnotation).exists()) {
                error "params.referenceAnnotation = '${referenceAnnotation}' does not exist. " +
                      "Point it at an InSituType-style annotation CSV (cell IDs in the index, " +
                      "labels in a 'sup.clust' column), or unset it to derive the reference " +
                      "from the pipeline's own annotation step."
            }
        }
        else if (skip_annotation) {
            error "The HVG benchmark needs a reference cell-type annotation, which is normally " +
                  "taken from the InSituType output for the \"none\" normalization at 100% HVG. " +
                  "That output is unavailable because skip_annotation = true. Either set " +
                  "skip_annotation = false, or set params.referenceAnnotation to an existing " +
                  "annotation CSV, or set skip_hvg_bench = true."
        }
    }
    // The goal metrics take the same reference labels for their marker AUROC.
    if (run_goal_metrics) {
        if (referenceAnnotation) {
            if (!file(referenceAnnotation).exists()) {
                error "params.referenceAnnotation = '${referenceAnnotation}' does not exist. " +
                      "Point it at an InSituType-style annotation CSV (cell IDs in the index, " +
                      "labels in a 'sup.clust' column), or unset it to derive the reference " +
                      "from the pipeline's own annotation step."
            }
        }
        else if (skip_annotation) {
            error "The goal metrics (skip_goal_metrics = false) need a reference cell-type annotation " +
                  "for their marker AUROC, which is normally taken from the InSituType output for " +
                  "the \"none\" normalization at 100% HVG. That output is unavailable because " +
                  "skip_annotation = true. Either set skip_annotation = false, or set " +
                  "params.referenceAnnotation to an existing annotation CSV, or set " +
                  "skip_goal_metrics = true."
        }
    }

    if (!skip_annotation && params.negative_features.toString().trim() &&
        !(params.negative_features.toString().trim() ==~ /[1-9][0-9]*/)) {
        error "params.negative_features = '${params.negative_features}' must be a positive whole number: " +
              "the number of negative-control features of the panel (probes or blank barcodes) " +
              "summed into total_counts_Negative. Leave it unset to count them from the store."
    }

    // ========================================================================
    // Normalization layers to run (params.normalizations)
    // ========================================================================
    // Names are matched to the implemented layers ignoring case, so that
    // SpaNorm-logpac selects spanorm-logpac; a name that is not implemented
    // is reported and skipped, and the run goes on with the layers it knows.
    def NORMALIZATIONS_AVAILABLE = ['none', 'cpm', 'cp10k', 'cp100', 'tmm', 'scran', 'deseq2',
                                    'areaNorm', 'scTransform', 'spanorm-logpac', 'spanorm-pearson']
    def normsRequested = params.normalizations.toString().trim().split(/\s+/).toList().findAll { it }
    def norms = []
    normsRequested.each { name ->
        def known = NORMALIZATIONS_AVAILABLE.find { it.equalsIgnoreCase(name) }
        if (known == null) {
            log.warn "params.normalizations: '${name}' is not implemented and is skipped; " +
                     "available: ${NORMALIZATIONS_AVAILABLE.join(' ')}"
        }
        else if (!norms.contains(known)) {
            norms.add(known)
        }
    }
    if (!norms.contains('none')) {
        error "params.normalizations = '${params.normalizations}' must include 'none', the " +
              "raw-count layer: the annotation reference and the raw-count rows of the " +
              "decision summary depend on it."
    }
    log.info "Normalization layers to run (${norms.size()}): ${norms.join(' ')}"

    // ========================================================================
    // HVG fractions for annotation and pathway (params.annotation_fractions)
    // ========================================================================
    // Fractions are compared by value and written the way the HVG selection
    // names its files (top_<fraction>_selected_hvg_per_method.csv: 1 -> 1.0,
    // 0.10 -> 0.1).
    def fracKey = { v ->
        try {
            return Double.toString(Double.parseDouble(v.toString().trim()))
        }
        catch (NumberFormatException e) {
            error "'${v}' is not a number: hvg_fractions, hvgThreshold and annotation_fractions " +
                  "take fractions between 0 and 1"
        }
    }
    def hvgFracKeys = params.hvg_fractions.toString().trim().split(/\s+/).toList()
                          .findAll { it }.collect { fracKey(it) }.unique()
    // a plain assignment: the DSL2 compiler rejects a `def` whose initializer
    // reads a name that is also a process input (hvgThreshold, annotation_agreement)
    thresholdKey = fracKey(hvgThreshold)
    if (!hvgFracKeys.contains(thresholdKey)) {
        error "hvgThreshold = '${hvgThreshold}' must be one of hvg_fractions ('${params.hvg_fractions}'): " +
              "the annotation agreement reads the annotations at that fraction."
    }
    def annoSetting = params.annotation_fractions.toString().trim()
    def annoFracs
    if (!annoSetting || annoSetting.equalsIgnoreCase('threshold')) {
        annoFracs = [thresholdKey]
    }
    else if (annoSetting.equalsIgnoreCase('all')) {
        annoFracs = hvgFracKeys.collect()
    }
    else {
        annoFracs = annoSetting.split(/\s+/).toList().findAll { it }.collect { fracKey(it) }.unique()
    }
    def annoOutside = annoFracs.findAll { !hvgFracKeys.contains(it) }
    if (annoOutside) {
        error "params.annotation_fractions = '${annoSetting}' must be a subset of hvg_fractions " +
              "('${params.hvg_fractions}'); not selected by the HVG selection: ${annoOutside.join(' ')}"
    }
    if (!annoFracs.contains(thresholdKey)) {
        error "params.annotation_fractions = '${annoSetting}' must include hvgThreshold (${hvgThreshold}), " +
              "the fraction the annotation agreement reads."
    }
    if (!skip_hvg_bench && !referenceAnnotation && !annoFracs.contains('1.0')) {
        if (!hvgFracKeys.contains('1.0')) {
            error "hvg_fractions ('${params.hvg_fractions}') must include 1.0 when the HVG benchmark " +
                  "runs without a referenceAnnotation: its reference labels are the annotation of " +
                  "the none layer at 1.0 (the full gene set)."
        }
        annoFracs.add('1.0')
        log.info "annotation_fractions: 1.0 added to '${annoSetting}' because the HVG benchmark runs " +
                 "without a referenceAnnotation and takes the 1.0 none-layer annotation as its reference labels"
    }
    if (run_goal_metrics && !referenceAnnotation && !annoFracs.contains('1.0')) {
        if (!hvgFracKeys.contains('1.0')) {
            error "hvg_fractions ('${params.hvg_fractions}') must include 1.0 when the goal metrics run " +
                  "(skip_goal_metrics = false) without a referenceAnnotation: their reference labels are " +
                  "the annotation of the none layer at 1.0 (the full gene set)."
        }
        annoFracs.add('1.0')
        log.info "annotation_fractions: 1.0 added to '${annoSetting}' because the goal metrics run " +
                 "without a referenceAnnotation and take the 1.0 none-layer annotation as their reference labels"
    }
    annoFracs = annoFracs.sort { Double.parseDouble(it) }
    log.info "HVG selection at ${hvgFracKeys.join(' ')}; annotation and pathway at ${annoFracs.join(' ')}"

    // ========================================================================
    // STEP 1: Read zarr
    // ========================================================================
    (countMatrix, rawMetadata) = readZarr(zarrFile, outputNorm)

    // ========================================================================
    // STEP 1b: Assign FOV identifiers (centralized)
    // ========================================================================
    (metadataMatrix, fovInfo) = assignFOV(rawMetadata, technology, outputNorm)

    // ========================================================================
    // STEP 2: Normalization (the layers of params.normalizations, in parallel)
    // ========================================================================
    // Each process is called only when its layer is listed, so the run holds
    // exactly the layers it was asked for. The outputs are gathered in a fixed
    // order, so that the collected list every downstream step receives is the
    // same from run to run; the size-factor outputs are not collected.
    def normOutputs = []
    if (norms.contains('areaNorm')) {
        (areaNormFile, areaSFFile) = areaNorm(countMatrix, metadataMatrix, outputNorm)
        normOutputs.add(areaNormFile)
    }
    if (norms.contains('cpm')) {
        (cpmNormFile, cpmSFFile) = cpmNorm(countMatrix, outputNorm)
        normOutputs.add(cpmNormFile)
    }
    if (norms.contains('cp10k')) {
        (cp10kNormFile, cp10kSFFile) = cp10kNorm(countMatrix, outputNorm)
        normOutputs.add(cp10kNormFile)
    }
    if (norms.contains('cp100')) {
        (cp100NormFile, cp100SFFile) = cp100Norm(countMatrix, outputNorm)
        normOutputs.add(cp100NormFile)
    }
    if (norms.contains('tmm')) {
        (tmmNormFile, tmmSFFile) = tmmNorm(countMatrix, outputNorm)
        normOutputs.add(tmmNormFile)
    }
    if (norms.contains('scran')) {
        (scranNormFile, scranSFFile) = scranNorm(countMatrix, outputNorm)
        normOutputs.add(scranNormFile)
    }
    if (norms.contains('deseq2')) {
        (deseq2NormFile, deseq2SFFile) = deseq2Norm(countMatrix, outputNorm)
        normOutputs.add(deseq2NormFile)
    }
    // the raw-count layer is mandatory (validated above)
    (noneFile, noneSFFile) = noneNorm(countMatrix, outputNorm)
    normOutputs.add(noneFile)
    if (norms.contains('scTransform')) {
        sctransformFile = scTransformV2(countMatrix, outputNorm)
        normOutputs.add(sctransformFile)
    }
    if (norms.contains('spanorm-logpac')) {
        spaNormFileLog = spaNormLog(countMatrix, metadataMatrix, outputNorm, separate_fovs, technology)
        normOutputs.add(spaNormFileLog)
    }
    if (norms.contains('spanorm-pearson')) {
        spaNormFilePears = spaNormPearson(countMatrix, metadataMatrix, outputNorm, separate_fovs, technology)
        normOutputs.add(spaNormFilePears)
    }

    // ========================================================================
    // STEP 3: Collect normalization outputs (the layers actually produced)
    // ========================================================================
    allNormDataCSVChannel = normOutputs[0]
    for (int i = 1; i < normOutputs.size(); i++) {
        allNormDataCSVChannel = allNormDataCSVChannel.concat(normOutputs[i])
    }
    allNormCollected = allNormDataCSVChannel.collect()

    // ========================================================================
    // STEP 4: HVG selection
    // ========================================================================
    hvgCSVChannel = hvg_selection(allNormDataCSVChannel, outputHVG)

    // ========================================================================
    // STEP 5: HVG upset plots
    // ========================================================================
    (_, selectedHVGCSV) = hvg_upset_plot(hvgCSVChannel.collect(), outputPlots, outputHVG)
    hvgCollected = selectedHVGCSV.collect()

    // ========================================================================
    // STEP 5b: HVG selections at the fractions of annotation_fractions
    // ========================================================================
    // hvg_fractions drives the HVG selection and the UpSet plot above; the
    // annotation and the pathway analysis consume only the fractions resolved
    // into annoFracs, one top_<fraction>_selected_hvg_per_method.csv each.
    annoHVGCSV = selectedHVGCSV.flatMap().filter { f ->
        def m = (f.name =~ /^top_([0-9.]+)_/)
        m ? annoFracs.contains(fracKey(m[0][1])) : false
    }

    // ========================================================================
    // STEP 5c: Spatial niche identification (BANKSY, per layer) and the
    //          pairwise ARI between layers
    // ========================================================================
    // Each layer is clustered on the genes it selects at the configured HVG
    // threshold. Default: empty channel when the step is skipped, so
    // generate_report still has something to consume for its `_nicheDone` input.
    nicheCollected = Channel.empty().collect()

    if (!skip_niche) {
        nicheHvgMask = selectedHVGCSV.flatMap().filter { f ->
            def m = (f.name =~ /^top_([0-9.]+)_/)
            m ? fracKey(m[0][1]) == thresholdKey : false
        }.first()
        (nicheSummary, nicheLabels, nicheTables, nicheRegions) = niche_identification(
            allNormDataCSVChannel,
            nicheHvgMask,
            metadataMatrix,
            tissueAnnotation,
            heAlignmentPath,
            pixelSize,
            outputEval + '/niche',
            datasetName
        )
        (nicheAri, nicheMeanAri) = niche_pairwise_ari(
            nicheLabels.collect(),
            outputEval + '/niche',
            datasetName
        )
        nicheCollected = nicheSummary.mix(nicheAri).mix(nicheMeanAri).collect()
    }

    // ========================================================================
    // STEP 6: Pathway analysis (at the annotation fractions)
    // ========================================================================
    // Default: empty channel when the pathway step is skipped, so generate_report
    // still has something to consume for its `_pathwayDone` input.
    pathwayDone = Channel.empty().collect()

    if (!skip_pathway) {
        (_, pathwayCSVs) = pathway_analysis_hvg(annoHVGCSV, outputPlots, outputPathway)
        pathwayDone = pathwayCSVs.collect()
    }

    // ========================================================================
    // STEP 7: GSVA (uncomment to enable; bin/plotters/gsva_plot.R reads its
    //         gene-set table from the environment variable
    //         BISTRO_GSVA_GENE_SETS)
    // ========================================================================
    //_ = gsva_analysis(selectedHVGCSV.flatMap(), allNormDataCSVChannel.collect(), outputPlots)

    // ========================================================================
    // STEP 8: Cell type annotation (InSituType, at the annotation fractions)
    // ========================================================================
    // Reference annotation eventually handed to hvg_benchmark or goal_metrics.
    // Declared here, outside the skip_annotation block, so it is always in
    // scope for STEP 12 and STEP 12b.
    // An explicit params.referenceAnnotation wins; otherwise it is derived from
    // the annotation outputs below.
    referenceAnnotationPath = referenceAnnotation ? file(referenceAnnotation) : null

    if (!skip_annotation) {
        scReferenceFile = file(params.scReferenceFile)
        controlFeatures = control_features(zarrFile, outputAnno)
        (annotations, annotationInputs) = insitutype_annotation(scReferenceFile, countMatrix, allNormCollected, metadataMatrix, annoHVGCSV, controlFeatures, outputAnno)
        palette_csv = cell_type_to_colormap(annotations.collect(), color_list)
        annoCollected = annotations.collect()

        // Reference annotation for HVG benchmark (from InSituType "none" at 100% HVG)
        if (!referenceAnnotation) {
            referenceAnnotationPath = annotations.flatten().filter { it.name ==~ /.*1.0_HVG_none_annotation\.csv/ }.first()
        }
    }


    // ========================================================================
    // STEP 10: FOV Batch Effect Evaluation
    // ========================================================================
    // Default: empty channel when the batch-effect stage is skipped, so
    // generate_report still has something to consume for its `_batchDone` input.
    batchDone = Channel.empty().collect()

    if (!skip_batch_effect) {
        (batchSummary, batchIntercepts, batchModels, batchFovSummary, batchTissueLs, batchDriftComp, batchDriftInt, batchDriftCenters, batchCellOverview, batchFovSignals, batchSignalDrift, batchSignalIntercepts) = batch_effect_evaluation(
            zarrFile,
            nextflowOutputPath,
            technology,
            tissueAnnotation,
            outputEval + '/batch_effect',
            datasetName,
            metadataMatrix,
            heAlignmentPath,
            pixelSize,
            allNormCollected,
            signalArgs
        )
        batchDone = batchSummary.mix(batchIntercepts).mix(batchFovSummary).mix(batchTissueLs).mix(batchDriftComp).mix(batchDriftInt).mix(batchDriftCenters).mix(batchSignalDrift).collect()
    }

    // ========================================================================
    // STEP 11: Transformation / Variance Stabilization Analysis
    // ========================================================================
    (transMeanVar, transSummary, transPC1) = transformation_analysis(
        zarrFile,
        nextflowOutputPath,
        outputEval + '/transformation',
        datasetName,
        technology,
        allNormCollected
    )

    // ========================================================================
    // STEP 12: HVG Selection Benchmark (per layer x fraction, parallelized)
    // ========================================================================
    layerNamesChannel = allNormDataCSVChannel.map { file ->
        def basename = file.getName().replaceAll('\\.csv$', '')
        def parts = basename.split('_')
        return parts[-1]
    }

    // Create all (layer, fraction) combinations for maximum parallelism
    hvgFractionsChannel = Channel.of(params.hvg_fractions.trim().split(/\s+/)).flatten()
    layerFractionPairs = layerNamesChannel.combine(hvgFractionsChannel)

    // The reference annotation (referenceAnnotationPath) is resolved at STEP 8:
    // either params.referenceAnnotation, or the InSituType output for the "none"
    // normalization at 100% HVG (1.0_HVG_none_annotation.csv). The combination
    // that would leave it unset -- skip_annotation with no explicit path -- is
    // rejected by the validation at the top of this workflow.

    // Default: empty channel when HVG benchmark is skipped, so generate_report
    // still has something to consume for its `_hvgBenchDone` input.
    hvgBenchCollected = Channel.empty().collect()

    if (!skip_hvg_bench) {
        hvgBenchResults = hvg_benchmark(
            zarrFile,
            nextflowOutputPath,
            technology,
            datasetName,
            layerFractionPairs.map { it[0] },
            layerFractionPairs.map { it[1] },
            outputEval + '/hvg_benchmark',
            referenceAnnotationPath,
            hvgCollected
        )
        hvgBenchCollected = hvgBenchResults.collect()
    }

    // ========================================================================
    // STEP 12b: Goal metrics (Phase 4 of the HVG benchmark alone, per layer,
    //           at the configured HVG threshold)
    // ========================================================================
    // Runs only when the HVG benchmark is skipped and skip_goal_metrics =
    // false; the reference labels are those of the benchmark
    // (referenceAnnotationPath, resolved at STEP 8). Default: empty channel,
    // so generate_report still has something to consume for its
    // `_goalMetricsDone` input.
    goalMetricsCollected = Channel.empty().collect()

    if (run_goal_metrics) {
        goalMetricsResults = goal_metrics(
            zarrFile,
            nextflowOutputPath,
            technology,
            datasetName,
            layerNamesChannel,
            thresholdKey,
            outputEval + '/goal_metrics',
            referenceAnnotationPath,
            hvgCollected
        )
        goalMetricsCollected = goalMetricsResults.collect()
    }

    // ========================================================================
    // STEP 13: Annotation Agreement
    // ========================================================================
    // Default: empty channel when the annotation step is skipped, so
    // generate_report still has something to consume for its `_ariDone` input.
    ariCollected = Channel.empty().collect()

    if (!skip_annotation) {
        ariResults = annotation_agreement(
            nextflowOutputPath + '/' + outputAnno,
            hvgThreshold,
            outputEval + '/annotation_agreement',
            datasetName,
            annoCollected
        )
        ariCollected = ariResults.collect()
    }

    // ========================================================================
    // STEP 14: Generate HTML Report (every configuration)
    // ========================================================================
    // The report runs whatever was skipped: the inputs of a skipped stage
    // arrive as empty lists, and the flags and the resolved lists tell the
    // generator which sections to mark as not computed (stages_computed.json).
    generate_report(
        nextflowOutputPath + '/' + outputEval,
        datasetName,
        'BISTRO_report.html',
        skip_hvg_bench ? 'true' : 'false',
        skip_annotation ? 'true' : 'false',
        skip_pathway ? 'true' : 'false',
        skip_batch_effect ? 'true' : 'false',
        skip_niche ? 'true' : 'false',
        run_goal_metrics ? 'false' : 'true',
        fov_signals ? 'true' : 'false',
        thresholdKey,
        norms.join(' '),
        hvgFracKeys.join(' '),
        annoFracs.join(' '),
        batchDone.ifEmpty([]),
        transSummary.mix(transPC1).collect(),
        hvgBenchCollected.ifEmpty([]),
        ariCollected.ifEmpty([]),
        pathwayDone.ifEmpty([]),
        nicheCollected.ifEmpty([]),
        goalMetricsCollected.ifEmpty([])
    )
}
