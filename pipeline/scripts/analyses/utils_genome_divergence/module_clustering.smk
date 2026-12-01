import json
import glob

configfile: "analyse.json"
configfile: "assemblies_annoted.json"
configfile: "assemblies_not_annoted.json"
ACCESSNB_ANNOTED = config["assembly_list_annoted"]
ACCESSNB_NOT_ANNOTED = config["assembly_list_not_annoted"]
nb_not_annoted = len(ACCESSNB_NOT_ANNOTED )
print(len(ACCESSNB_NOT_ANNOTED ))
annoted_set = set(ACCESSNB_ANNOTED)
ACCESSNB_NOT_ANNOTED = [
    x for x in ACCESSNB_NOT_ANNOTED
    if x not in annoted_set
]
print(len(ACCESSNB_NOT_ANNOTED ))
if len(ACCESSNB_NOT_ANNOTED ) < nb_not_annoted :
    print("Acessions have been removed from not annoated accessions")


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

#with open(pathResources + "organisms_data") as reader:
#    """
#    Creates the list of accession numbers
#    """
#    ACCESSNB = []
#    for line in reader.readlines()[1:]:
#        line_data = line.strip().split('\t')
#        if line_data[-1] != 'None': # if there is an existing URL
#            ACCESSNB.append(line_data[2])

FINAL = ACCESSNB_ANNOTED + ACCESSNB_NOT_ANNOTED

def get_clades_dist(wildcards):
    clades = [Path(x).stem.split("_")[0] for x in glob.glob(pathGTDriftGlobalResults + GLOBAL_RESULTS + "minHash/" + f"hashlists/*_hashlist.txt")]
    return expand(pathGTDriftGlobalResults + GLOBAL_RESULTS + "Clades/{clade}/dist.txt", clade=clades)

def get_clades_clusters(wildcards):
    clades = [Path(x).stem.split("_")[0] for x in glob.glob(pathGTDriftGlobalResults + GLOBAL_RESULTS + "minHash/" + f"hashlists/*_hashlist.txt")]
    return expand(pathGTDriftGlobalResults + GLOBAL_RESULTS + "Clades/{clade}/filtered_clustered_species", clade=clades)

def get_clades_pair_lists(wildcards):
    clades = [Path(x).stem.split("_")[0] for x in glob.glob(pathGTDriftGlobalResults + GLOBAL_RESULTS + "minHash/" + f"hashlists/*_hashlist.txt")]
    return expand(pathGTDriftGlobalResults + GLOBAL_RESULTS + "Clades/{clade}/species_pairs", clade=clades)

rule all:
    input:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "filtered_organisms_data"

rule pairs:
    input:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "Clades/{clade}/dist.txt"
    output:
        temp(pathGTDriftGlobalResults + GLOBAL_RESULTS + "Clades/{clade}/species_pairs")
    params:
        t = config["threshold"]
    shell:
        """
        python3 ../utils_genome_divergence/python/cluster_species.py -i {input} -t {params.t} -o {output}
        """

rule concatenate_pair_lists:
    input:
        get_clades_pair_lists
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "total_pair_list"
    shell:
        """
        cat {pathGTDriftGlobalResults}{GLOBAL_RESULTS}Clades/*/species_pairs > {pathGTDriftGlobalResults}{GLOBAL_RESULTS}pairs_step2
        cat {pathGTDriftGlobalResults}{GLOBAL_RESULTS}pairs_step1 {pathGTDriftGlobalResults}{GLOBAL_RESULTS}pairs_step2 > {output}
        """

rule silixx:
    input:
        dist = pathGTDriftGlobalResults + GLOBAL_RESULTS + "Clades/{clade}/dist.txt",
        pair = pathGTDriftGlobalResults + GLOBAL_RESULTS + "Clades/{clade}/species_pairs"
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "Clades/{clade}/clustered_species"
    shell:
        """
        silixx $(($(wc -l < {input.dist})-1)) {input.pair} > {output}
        """

rule silixx_full:
    input:
        dist = get_clades_dist,
        pair = pathGTDriftGlobalResults + GLOBAL_RESULTS + "total_pair_list"
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "full_clustered_species"
    shell:
        """
        for file in {pathGTDriftGlobalResults}{GLOBAL_RESULTS}Clades/*/dist.txt;
        do
            tail -n+2 "$file"
        done > {pathGTDriftGlobalResults}{GLOBAL_RESULTS}full_dist.txt
        silixx $(($(wc -l < {pathGTDriftGlobalResults}{GLOBAL_RESULTS}full_dist.txt))) {input.pair} > {output}
        rm {pathGTDriftGlobalResults}{GLOBAL_RESULTS}full_dist.txt
        """


rule filter_clusters:
    """
    Removes all species which do not share a cluster with any other
    """
    input:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "full_clustered_species"
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "filtered_clustered_species"
    shell:
        """
        python3 ../utils_genome_divergence/python/filter_clusters.py -i {input} -o {output}
        """

rule filter_org_data:
    input:
        clust = pathGTDriftGlobalResults + GLOBAL_RESULTS + "filtered_clustered_species",
        org_data = ancient(pathGTDriftData + "organisms_data")
    output:
        #filtered = pathResources + "filtered_organisms_data",
        filtered = pathGTDriftGlobalResults + GLOBAL_RESULTS + "filtered_organisms_data",
        spec_list = pathGTDriftGlobalResults + GLOBAL_RESULTS + "list_species_to_process"
    shell:
        """
        awk -F '\t' '{{print $2}}' {input.clust} > {output.spec_list}
        python3 ../utils_genome_divergence/python/filter_org_data.py -i {input.clust} -d {input.org_data} -o {output.filtered}
        """