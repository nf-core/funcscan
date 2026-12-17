process CONTIG_ID_MAPPING {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::python=3.11.0 conda-forge::biopython=1.80 conda-forge::pandas=1.5.2"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-27978155697a3671f3ef9aead4b5c823a02cc0b7:548df772fe13c0232a7eab1bc1deb98b495a05ab-0' :
        'biocontainers/mulled-v2-27978155697a3671f3ef9aead4b5c823a02cc0b7:548df772fe13c0232a7eab1bc1deb98b495a05ab-0' }"

    input:
    tuple val(meta), path(original_fasta), path(annotated_fasta), path(annotated_gbk)

    output:
    tuple val(meta), path("${meta.id}.contig_id_map.tsv"), emit: tsv
    path "versions.yml"                                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script: // This script is bundled with the pipeline, in nf-core/funcscan/bin/
    """
    contig_id_mapping.py \\
        --sample ${meta.id} \\
        --original ${original_fasta} \\
        --annotated_fasta ${annotated_fasta} \\
        --annotated_gbk ${annotated_gbk} \\
        --output ${meta.id}.contig_id_map.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        contig_id_mapping: \$(contig_id_mapping.py --version | sed 's/contig_id_mapping //g')
    END_VERSIONS
    """
}
