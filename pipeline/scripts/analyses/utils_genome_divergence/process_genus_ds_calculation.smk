import json
import glob
import os

configfile: "analyse.json"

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


part     = config["partition"]
max_part = config["max_part"]
full_part = f"{part}-{max_part}"

# Function to load JSON files
def load_json(file_path):
    with open(file_path, 'r') as file:
        return json.load(file)

# Assign environment variables
globals().update(load_json("../environment_path.json"))

def get_gen_codes(wildcards):
    """
    Takes in the pair and returns the genetic code to use in seaview for each species of the pair
    """

    pair = wildcards.pair

    spec1 = pair.strip().split("-")[0]
    spec2 = pair.strip().split("-")[1]

    tax1 = ""
    tax2 = ""

    code1 = ""
    code2 = ""
    print(spec1 + "<====>" +spec2)
    with open(pathGTDriftGlobalResults + GLOBAL_RESULTS + "filtered_organisms_data", "r") as reader:
        for line in reader.readlines():
            splitline = line.strip().split("\t")
            if spec1 in splitline[2]:
                tax1 = splitline[1]
            if spec2 in splitline[2]:
                tax2 = splitline[1]
            if tax1!= "" and tax2 != "":
                break
    print("TAXID "+ tax1 + "<====>" +tax2)
    
    with open(pathGTDriftResource + "ncbi_taxdump/nodes.dmp", "r") as reader:
        for line in reader.readlines():
            splitline = line.strip().split("\t|\t")
            if tax1 in splitline[0]:
                code1 = splitline[6]
            if tax2 in splitline[0]:
                code2 = splitline[6]
            if code1 != "" and code2 != "":
                break
    print("CODE "+ code1 + "<====>" +code2)
    return [code1, code2]

def get_genus_pairs(wildcards):
    cp_output_genus = pathGTDriftGlobalResults + GLOBAL_RESULTS + "list_pairs_genus"
    GENUS_PAIRS = []
    with open(cp_output_genus, "r") as reader:
        l = reader.readlines()

        # Getting the range to extract
        fract = float(len(l) / max_part)

        # We reduce the start by one to account for arrays starting from 0
        start = (float(part) - 1.) * float(fract)
        end   = start + fract

        # We round up the start and end
        start = int(start)

        # Sometimes the end float for the last partition has a 0.999... decimal instead of being a whole.
        end   = int(end) + (end % 1 > 0.999)
        
        part_pairs = l[start:end]
    for line in part_pairs:
        GENUS_PAIRS.append(line.strip())
    return expand(pathGTDriftGlobalResults + GLOBAL_RESULTS + "seaview_alignment/Per_BUSCO_Alignments/{pair}/full_alignment.dNdS", pair=GENUS_PAIRS)

rule all:
    input:
        #pathGTDriftGlobalResults + GLOBAL_RESULTS + "seaview_alignment/Alignment_Summaries/genus_level_full_alignment.dNdS"
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "seaview_alignment/Alignment_Summaries/genus_level_" + full_part + "_full_alignment.dNdS",
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "filtered_organisms_data" # Utilise dans get_genus_pairs, mais si absent get_genus_pairs ne renvoie pas d'erreur

rule separate_by_pair_genus:
    """
    For this rule, we do not specify the inputs.
    If we did, then snakemake would check if the input was updated, and if it was, it would run the rule for EVERY pair.
    We want it to only run the rule for missing pairs, so we only specify the output so it only checks for missing pairs.
    """
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "seaview_alignment/Per_BUSCO_Alignments/{pair}/busco_pairs"
    shell:
        """
        mkdir -p {pathGTDriftGlobalResults}{GLOBAL_RESULTS}seaview_alignment/Per_BUSCO_Alignments/{wildcards.pair}
        python3 ../utils_genome_divergence/python/separate_by_pair.py -p {wildcards.pair} -b {pathGTDriftGlobalResults}{GLOBAL_RESULTS}busco_pairs_genus -o {output}
        """

rule seaview_genus:
    input:
        pair  = pathGTDriftGlobalResults + GLOBAL_RESULTS + "seaview_alignment/Per_BUSCO_Alignments/{pair}/busco_pairs",
        busco = pathGTDriftGlobalResults + GLOBAL_RESULTS + "busco_full.fa",
        db    = pathGTDriftGlobalResults + GLOBAL_RESULTS + "busco_full.fa.ndb"
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "seaview_alignment/Per_BUSCO_Alignments/{pair}/per_busco_alignment.dNdS"
    params:
        codes = get_gen_codes
    shell:
        """
        mkdir -p /tmp/rl_seaview_tmp
        csh ../utils_genome_divergence/bash/Aln_dNdS_run_all.csh {input.pair} {input.busco} {wildcards.pair} {params.codes[0]} {params.codes[1]} {output}
        """

rule get_medians_genus:
    input:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "seaview_alignment/Per_BUSCO_Alignments/{pair}/per_busco_alignment.dNdS"
    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "seaview_alignment/Per_BUSCO_Alignments/{pair}/full_alignment.dNdS"
    shell:
        """
        python3 ../utils_genome_divergence/python/median_dnds.py -i {input} -o {output}
        """


rule summarize_genus:
    input:
        pairs=get_genus_pairs,
        filtered=pathGTDriftGlobalResults + GLOBAL_RESULTS + "filtered_organisms_data"

    output:
        pathGTDriftGlobalResults + GLOBAL_RESULTS + "seaview_alignment/Alignment_Summaries/genus_level_" + full_part + "_full_alignment.dNdS"
    shell:
        """
        echo -e "Species 1\tSpecies 2\tmedian dN\tmedian dS\tmedian dN/dS\tnb busco genes" > {output}
        elt=' ' read -r -a array <<< "{input.pairs}"
        for align in ${{array[@]}};
        do
            if [ $(wc -l < "$align") -gt 1 ]; then tail -n+2 "$align" >> {output}; fi
        done
        """