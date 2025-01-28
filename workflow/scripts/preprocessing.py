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
parser.add_argument("-o3", "--output_stats", required=False,
                          type=str, dest="o3", help="Name of summary stats file.")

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

if args.o3 is None:
    args.o3 = "./summary_stats.csv"
else:
    args.o3 = args.o3

def pre_processing(df,method_name,sample_name):

    R1_prior = df[df['qseqid'].str.endswith('/1')]['qseqid'].nunique()
    R2_prior = df[df['qseqid'].str.endswith('/2')]['qseqid'].nunique()
    reads_prior = df.qseqid.nunique()
    mean_hits_perR1 = df[df['qseqid'].str.endswith('/1')].groupby('qseqid').size().mean()
    median_hits_perR1 = df[df['qseqid'].str.endswith('/1')].groupby('qseqid').size().median()
    mode_hits_perR1 = df[df['qseqid'].str.endswith('/1')].groupby('qseqid').size().mode()[0]
    mean_hits_perR2 = df[df['qseqid'].str.endswith('/2')].groupby('qseqid').size().mean()
    median_hits_perR2 = df[df['qseqid'].str.endswith('/2')].groupby('qseqid').size().median()
    mode_hits_perR2 = df[df['qseqid'].str.endswith('/2')].groupby('qseqid').size().mode()[0]
    
    df_post = df[df.sskingdoms != '0']
    R1_post_king = df_post[df_post['qseqid'].str.endswith('/1')]['qseqid'].nunique()
    R2_post_king = df_post[df_post['qseqid'].str.endswith('/2')]['qseqid'].nunique()
    reads_post_king = df_post.qseqid.nunique()
    mean_hits_perR1_post_king = df_post[df_post['qseqid'].str.endswith('/1')].groupby('qseqid').size().mean()
    median_hits_perR1_post_king = df_post[df_post['qseqid'].str.endswith('/1')].groupby('qseqid').size().median()
    mode_hits_perR1_post_king = df_post[df_post['qseqid'].str.endswith('/1')].groupby('qseqid').size().mode()[0]
    mean_hits_perR2_post_king = df_post[df_post['qseqid'].str.endswith('/2')].groupby('qseqid').size().mean()
    median_hits_perR2_post_king = df_post[df_post['qseqid'].str.endswith('/2')].groupby('qseqid').size().median()
    mode_hits_perR2_post_king = df_post[df_post['qseqid'].str.endswith('/2')].groupby('qseqid').size().mode()[0]
    
    summaryStats_df = pd.DataFrame({
        "nR1_prior": [R1_prior],
        "nR2_prior": [R2_prior],
        "nreads_prior": [reads_prior],
        "nR1_post_king": [R1_post_king],
        "nR2_post_king": [R2_post_king],
        "nReads_post_king": [reads_post_king],
        "mean_hits_perR1": [mean_hits_perR1],
        "median_hits_perR1":[median_hits_perR1],
        "mode_hits_perR1":[mode_hits_perR1],
        "mean_hits_perR2": [mean_hits_perR2],
        "median_hits_perR2":[median_hits_perR2],
        "mode_hits_perR2":[mode_hits_perR2],
        "mean_hits_perR1_post_king": [mean_hits_perR1_post_king],
        "median_hits_perR1_post_king": [median_hits_perR1_post_king],
        "mode_hits_perR1_post_king": [mode_hits_perR1_post_king],
        "mean_hits_perR2_post_king": [mean_hits_perR2_post_king],
        "median_hits_perR2_post_king": [median_hits_perR2_post_king],
        "mode_hits_perR2_post_king": [mode_hits_perR2_post_king],
        "method": method_name,
        "sample": sample_name
})
    df['read_type'] = df['qseqid'].str.strip().str[-1]
    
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
    df_name_a = df_name_a[df_name_a['count'] >= 10]
    #for single read types half threshold
    df_name_b = df_name_b[df_name_b['count'] >= 5]
    
    df_name_a['method'] = method_name
    df_name_b['method'] = method_name
    df_name_a['sample'] = sample_name
    df_name_b['sample'] = sample_name


    return df_kingdom_a, df_name_a, df_kingdom_b, df_name_b, summaryStats_df


df = pd.read_csv(args.f, 
                 sep='\t',
                 names= ["qseqid", "stitle", "evalue", "bitscore", "staxids", "sscinames","sskingdoms"],
                 header=0)

x = df.groupby(['qseqid','sscinames']).size().reset_index()

#if reads map to more one species they are too ambigious and we ignore them
ambigous_reads = x[x['qseqid'].duplicated()]['qseqid'].tolist()
df = df[~df["qseqid"].isin(ambigous_reads)]

k_df, n_df, k_df_readType, n_df_readType, s_df = pre_processing(df, args.m, args.s)

k_readType = args.o1.replace('.csv', '_ReadType.csv')
n_readType = args.o2.replace('.csv', '_ReadType.csv')

k_df.to_csv(args.o1, index=False, sep='\t')
k_df_readType.to_csv(k_readType, index=False, sep='\t')

n_df.to_csv(args.o2, index=False, sep='\t')
n_df_readType.to_csv(n_readType, index=False, sep='\t')

s_df.to_csv(args.o3, index=False, sep='\t')

