import os
import fnmatch
import pandas as pd
from pprint import pprint
import argparse

parser = argparse.ArgumentParser(description='Pre-process the diamond/blast output.')

parser.add_argument("-f", "--filepath", required=True,
                          type=str, dest="f", help="Path to diamond/blast output file. Following format is required: 6 qseqid stitle evalue bitscore staxids sscinames sskingdoms.")
parser.add_argument("-m", "--method", required=False,
                          type=str, dest="m", help="Assign name to output files in seperate column.")
parser.add_argument("-s", "--sample", required=False,
                          type=str, dest="s", help="Assign name to output files in seperate column.")
parser.add_argument("-o1", "--output_kingdom", required=False,
                          type=str, dest="o1", help="Name of kingdom summary file.")
parser.add_argument("-o2", "--output_species", required=False,
                          type=str, dest="o2", help="Name of species summary file.")

args = parser.parse_args()

if args.m is None:
    args.m = "M1"
else:
    args.m = args.m

if args.s is None:
    args.s = "S1"
else:
    args.s = args.s

if args.o1 is None:
    args.o1 = "./kingdom_summary.csv"
else:
    args.o1 = args.o1

if args.o2 is None:
    args.o2 = "./species_summary.csv"
else:
    args.o2 = args.o2


def pre_processing(df,method_name,sample_name):

    # qseqid = name of sequence blasted (here, unmapped read names)
    df['read_type'] = df['qseqid'].str.strip().str[-1]
    
    # sscinames = species name, sskingdoms = kingdom names
    df_summary_a = df.groupby(['sscinames','sskingdoms']).size().reset_index()
    df_summary_a = df_summary_a.rename(columns={df_summary_a.columns[2]: 'count'})

    #need to see if there are differences between R1 and R2
    df_summary_b = df.groupby(['sscinames','sskingdoms','read_type']).size().reset_index()
    df_summary_b = df_summary_b.rename(columns={df_summary_b.columns[3]: 'count'})

    df_kingdom_a = df_summary_a.groupby(['sskingdoms']).sum('count').reset_index()
    df_kingdom_b = df_summary_b.groupby(['sskingdoms','read_type']).sum('count').reset_index()
    df_kingdom_a['method'] = method_name
    df_kingdom_b['method'] = method_name
    df_kingdom_a['sample'] = sample_name
    df_kingdom_b['sample'] = sample_name

    #unknown ones, add no additional value in analysis
    df_name_a = df_summary_a[df_summary_a.sskingdoms != '0']
    df_name_b = df_summary_b[df_summary_b.sskingdoms != '0']
    #majority of reads have only low number of hits, which is probably not as interesting
    # df_name_a = df_name_a[df_name_a['count'] >= 10]
    # #for single read types half threshold
    # df_name_b = df_name_b[df_name_b['count'] >= 5]
    
    df_name_a['method'] = method_name
    df_name_b['method'] = method_name
    df_name_a['sample'] = sample_name
    df_name_b['sample'] = sample_name

    return df_kingdom_a, df_name_a, df_kingdom_b, df_name_b

#TODO: can we maybe do it with chunk sizes instead of reading in everything ?

df = pd.read_csv(args.f, 
                 sep='\t',
                 names= ["qseqid", "stitle", "evalue", "bitscore", "staxids", "sscinames","sskingdoms"],
                 header=0)

x = df.groupby(['qseqid','sscinames']).size().reset_index()

#if reads map to more than one species they are too ambigious and we ignore them
ambigous_reads = x[x['qseqid'].duplicated()]['qseqid'].tolist()
df = df[~df["qseqid"].isin(ambigous_reads)]

k_df, n_df, k_df_readType, n_df_readType = pre_processing(df, args.m, args.s)


k_readType = args.o1.replace('.csv', '_ReadType.csv')
n_readType = args.o2.replace('.csv', '_ReadType.csv')

k_df.to_csv(args.o1, index=False, sep='\t')
k_df_readType.to_csv(k_readType, index=False, sep='\t')

n_df.to_csv(args.o2, index=False, sep='\t')
n_df_readType.to_csv(n_readType, index=False, sep='\t')

# s_df.to_csv(args.o3, index=False, sep='\t')

