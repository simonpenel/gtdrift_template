import json
import glob
import os

configfile: "analyse.json"
part     = config["partition"]
max_part = config["max_part"]
threshold = config["genus_threshold"]

# Function to load JSON files
def load_json(file_path):
    with open(file_path, 'r') as file:
        return json.load(file)

# Assign environment variables
globals().update(load_json("../environment_path.json"))

# Name of global results directory.
# ---------------------------------
# The directory is located in pathGTDriftGlobalResults
GLOBAL_RESULTS = config["global_analyse_dir_name"]


rule all:
    input:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "genus_full_representative_species"

rule concatenate:
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "seaview_alignment/Alignment_Summaries/genus_level_full_alignment.dNdS"
    shell:
        """
        echo -e "Species 1\tSpecies 2\tmedian dN\tmedian dS\tmedian dN/dS\tnb busco genes" > {output}
        for f in {pathGTDriftGlobalResults}{GLOBAL_RESULTS}seaview_alignment/Alignment_Summaries/genus_level_*-{max_part}_full_alignment.dNdS;
        do
            tail -n+2 $f
        done >> {output}
        """

rule filter_genus:
    input:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "seaview_alignment/Alignment_Summaries/genus_level_full_alignment.dNdS"
    output:
        pairs = pathGTDriftGlobalResults + GLOBAL_RESULTS + "genus_close_species_pairs",
        full = pathGTDriftGlobalResults + GLOBAL_RESULTS + "genus_list_processed_species"
    shell:
        """
        python3 ../utils_genome_divergence/python/filter_pairs.py -i {input} -t {threshold} -o {output.pairs} -f {output.full}
        """

rule silixx_genus:
    input:
        pairs = pathGTDriftGlobalResults + GLOBAL_RESULTS + "genus_close_species_pairs",
        full = pathGTDriftGlobalResults + GLOBAL_RESULTS + "genus_list_processed_species"
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "genus_clustered_species"
    shell:
        """
        silixx $(wc -l < {input.full}) {input.pairs} > {output}
        """

rule filter_clusters_genus:
    """
    Removes all species which do not share a cluster with any other
    """
    input:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "genus_clustered_species"
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "filtered_genus_clustered_species"
    shell:
        """
        python3 ../utils_genome_divergence/python/filter_clusters.py -i {input} -o {output}
        """

checkpoint matrix_cluster_genus:
    """
    Generate a pseudo-distance matrix using dS for each cluster
    """
    input:
        clust = pathGTDriftGlobalResults + GLOBAL_RESULTS + "filtered_genus_clustered_species",
        ds = pathGTDriftGlobalResults + GLOBAL_RESULTS + "seaview_alignment/Alignment_Summaries/genus_level_full_alignment.dNdS"
    output:
        directory(pathGTDriftGlobalResults + GLOBAL_RESULTS + "Genus_Clustering")
    shell:
        """
        mkdir -p {pathGTDriftGlobalResults}{GLOBAL_RESULTS}Genus_Clustering
        python3 ../utils_genome_divergence/python/generate_matrix.py -i {input.clust} -d {input.ds} -l "Genus" -o {pathGTDriftGlobalResults}{GLOBAL_RESULTS}Genus_Clustering/
        """


"""
Make check for all clusters in genus for getting representatives, and then repeat for genus
"""

def check_genus_clusters(wildcards):
    cp_clusters_genus = checkpoints.matrix_cluster_genus.get(**wildcards).output[0]
    return expand(pathGTDriftGlobalResults + GLOBAL_RESULTS + "Genus_Clustering/cluster_{clust}_representative_species", clust = glob_wildcards(os.path.join(cp_clusters_genus, 'cluster_{clust}_matrix.txt')).clust)

rule get_representatives_genus:
    """
    Get representative for each cluster on genus step
    """
    input:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "Genus_Clustering/cluster_{clust}_matrix.txt"
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "Genus_Clustering/cluster_{clust}_representative_species"
    shell:
        """
        Rscript {pathGTDriftScripts}analyses/utils_genome_divergence/R/get_representatives.R {input} {output}
        #apptainer exec docker://gitlab-registry.in2p3.fr/lbbe/poleinfo/rockercustom:latest Rscript {pathGTDriftScripts}analyses/utils_genome_divergence/R/get_representatives.R {input} {output}
        """

rule concatenate_rep_genus:
    """
    Concatenate all representatives for genus clusters alongside orphans
    """
    input:
        check_genus_clusters
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "genus_full_representative_species"
    shell:
        """
        cat {pathGTDriftGlobalResults}{GLOBAL_RESULTS}Genus_Clustering/cluster_*_representative_species  {pathGTDriftGlobalResults}{GLOBAL_RESULTS}list_orphans_genus > {output}
        """

