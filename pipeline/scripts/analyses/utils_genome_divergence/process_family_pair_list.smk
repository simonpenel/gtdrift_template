import json
import glob
import os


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


# Name of global results directory.
# ---------------------------------
# The directory is located in pathGTDriftGlobalResults
GLOBAL_RESULTS = config["global_analyse_dir_name"]

# Name of genome specific results directory.
# ------------------------------------------
# The directory is located in genome_assembly/{accession}/analyses/
GENOME_RESULTS = config["analyse_dir_name"]

#BUSCO_DIR = config["busco_dir"]

# Function to load JSON files
def load_json(file_path):
    with open(file_path, 'r') as file:
        return json.load(file)

# Assign environment variables
globals().update(load_json("../environment_path.json"))


rule all:
    input:
        fam = pathGTDriftGlobalResults + GLOBAL_RESULTS   + "list_pairs_family",
        singles = pathGTDriftGlobalResults + GLOBAL_RESULTS  + "list_orphans_family",
        busco = pathGTDriftGlobalResults + GLOBAL_RESULTS  + "busco_pairs_family"

rule get_family_list:
    input:
        tax_data = "gca_taxonomy.tsv",
        species = pathGTDriftGlobalResults + GLOBAL_RESULTS +  "genus_full_representative_species"
    output:
        fam = pathGTDriftGlobalResults + GLOBAL_RESULTS +  "list_pairs_family",
        singles = pathGTDriftGlobalResults + GLOBAL_RESULTS +  "list_orphans_family"
    shell:
        """
        python3 ../utils_genome_divergence/python/generate_pairs.py -i {input.species} -t {input.tax_data} -l "Family" -o {output.fam} -s {output.singles}
        """

rule create_pair_list_family:
    input:
        pairs = pathGTDriftGlobalResults + GLOBAL_RESULTS + "list_pairs_family",
        busco = pathGTDriftGlobalResults + GLOBAL_RESULTS +  "busco_full.fa"
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS +  "busco_pairs_family"
    shell:
        """
        python3 ../utils_genome_divergence/python/create_busco_pairs.py -i {input.pairs} -b {input.busco} -o {output}
        """