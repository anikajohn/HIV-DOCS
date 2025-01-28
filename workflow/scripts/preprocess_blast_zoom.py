#!/usr/bin/env python
# coding: utf-8


import pandas as pd
import argparse
import numpy as np


parser = argparse.ArgumentParser(description='Pre-process the diamond/blast output.')

parser.add_argument("-f", "--filepath", required=True,
                          type=str, dest="f", help="Path to blast output file. column1=query_name, column2=accession_nb + more info")
parser.add_argument("-o", "--output", required=False,
                          type=str, dest="o", help="File listing number of queries per acession number")

args = parser.parse_args()


def pre_processing(file_path):
    
    try:
        # Attempt to read the file
        df = pd.read_csv(file_path, sep='\t', header=None)
    
        df[["Acession_nb", "Description"]] = df[1].str.split(n=1, expand=True)
        df_summary = df.groupby(["Acession_nb"]).size().reset_index()
        df_summary = df_summary.rename(columns={0: "Count"})
    
    except pd.errors.EmptyDataError:
        df_summary = pd.DataFrame({"Acession_nb" : [np.nan], "Count" : [np.nan]})
        
    return df_summary


df_blast = pre_processing(args.f)

df_blast.to_csv(args.o, index=False)  

# if df_blast == 'Empty':
#     pass
# else:
#     df_blast.to_csv(args.o, index=False)  