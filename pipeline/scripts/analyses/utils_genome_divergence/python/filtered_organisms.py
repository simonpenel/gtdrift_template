import sys
import pandas as pd
import argparse
import json
import os
import subprocess
from pathlib import Path


def load_json(file_path):
    with open(file_path, "r") as file:
        return json.load(file)

def get_organims_data_array(file):
    print("Load organism description data ["+ file+"]...")
    df = pd.read_csv(file, sep='\t', header=0,dtype={'Taxid': "str"})
    print("Transform into array ...")
    #Species Name	Taxid	Assembly Accession	Existing Annotation	Existing Protein Sequence	URL
    data_array = df[['Species Name','Taxid','Assembly Accession','Existing Annotation','Existing Protein Sequence','URL']].to_numpy()    
    print("Ok.")
    return data_array

parser = argparse.ArgumentParser(description='')
parser.add_argument('-i', '--input', 
    type=str,
    required=True,
    help='Path of the current organism_data file')
parser.add_argument('-o', '--output', 
    type=str,
    required=True,
    help='Path of the filtred organism_data file')    

args = parser.parse_args()

# Specify the organisms_data file
genomes_data_file = args.input

# Specify the filtred organisms_data file
genomes_data_file_output = args.output
selected = []
with open("assemblies_annoted.json", "r") as file_annoted, open("assemblies_not_annoted.json", "r") as file_not_annoted:
    annoted = json.load(file_annoted)
    assembly_list_annoted = list(annoted["assembly_list_annoted"])
    not_annoted = json.load(file_not_annoted)
    assembly_list_not_annoted = list(not_annoted["assembly_list_not_annoted"])
    tab_organisms = get_organims_data_array(genomes_data_file)
    for line in tab_organisms:
        accession = line[2]
        if accession in assembly_list_annoted:
            selected.append(line)
        if accession in assembly_list_not_annoted:
            selected.append(line)
pd.DataFrame(selected).to_csv(genomes_data_file_output,na_rep="None",sep='\t', header=False, index=False)            
