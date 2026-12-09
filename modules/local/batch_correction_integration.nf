process BATCH_CORRECT_INTEGRATION {
    tag "${gid}"
    label 'process_high'

    container "${params.container_seurat}"

    input:
    tuple val(gid), path(rds_m)
    tuple val(gid_h), path(rds_h)
    tuple val(gid_r), path(rds_r)
    tuple val(gid_c), path(rds_c)
//    tuple val(gid_s), path(rds_s)
    tuple val(gid_l), path(rds_l)
    val(species)
    val(npcs)
    val(resolution_list)
    path(rmd)
    path(scRNA_functions)

    output:
    tuple val(gid), path ("*.html")                 , emit:logs

    script:
    def args = task.ext.args ?: ''
    """
    Rscript -e 'rmarkdown::render("${rmd}",
        params=list(gid="$gid",
            mergedObj="$rds_m",
            harmonyObj="$rds_h",
            ccaObj="$rds_c",
            rpcaObj="$rds_r",
            ligerObj="$rds_l",
            npcs="$npcs",
            resolution_list="$resolution_list",
            scRNA_functions="$scRNA_functions",
            testing="N"),
        output_file = "${gid}_batch_correction_integration.html")'
    """
/*
    This was removed from the params in the Rscript and will be reintroduced in a later version       # scviObj="$rds_s",
*/
    stub:
    """
    touch ${gid}_batch_correction_integration.html
    """
}
