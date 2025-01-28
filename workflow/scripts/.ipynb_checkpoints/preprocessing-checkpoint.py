{
 "cells": [
  {
   "cell_type": "code",
   "execution_count": 1,
   "id": "02054fc9-7268-41bb-9479-27a963d72e81",
   "metadata": {},
   "outputs": [],
   "source": [
    "import os\n",
    "import fnmatch\n",
    "import pandas as pd\n",
    "from pprint import pprint\n",
    "import seaborn as sns\n",
    "import argparse"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 9,
   "id": "6f8334e6-0ad1-4e83-b0a1-fa78fe284498",
   "metadata": {},
   "outputs": [
    {
     "name": "stdout",
     "output_type": "stream",
     "text": [
      "None\n"
     ]
    }
   ],
   "source": [
    "parser = argparse.ArgumentParser(description='Pre-process the diamond/blast output.')\n",
    "\n",
    "parser.add_argument(\"-f\", \"--filepath\", required=True,\n",
    "                          type=str, dest=\"f\", help=\"Path to diamond/blast output file. Following format is required: 6 qseqid stitle evalue bitscore staxids sscinames sskingdoms.\")\n",
    "parser.add_argument(\"-m\", \"--method\", required=False,\n",
    "                          type=str, dest=\"m\", help=\"Assign name to output files in seperate column.\")\n",
    "parser.add_argument(\"-o1\", \"--output_kingdom\", required=False,\n",
    "                          type=str, dest=\"o1\", help=\"Name of kingdom summary file.\")\n",
    "parser.add_argument(\"-o2\", \"--output_species\", required=False,\n",
    "                          type=str, dest=\"o2\", help=\"Name of species summary file.\")\n",
    "parser.add_argument(\"-o3\", \"--output_stats\", required=False,\n",
    "                          type=str, dest=\"o3\", help=\"Name of summary stats file.\")\n",
    "\n",
    "args = parser.parse_args()\n",
    "print(args.o1)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 11,
   "id": "7cc0efbd-89a4-43d9-9d0c-089eea0fa683",
   "metadata": {},
   "outputs": [
    {
     "name": "stdout",
     "output_type": "stream",
     "text": [
      "hey\n"
     ]
    }
   ],
   "source": [
    "if args.m is None:\n",
    "    args.m = \"M1\"\n",
    "else\n",
    "    args.m = args.m\n",
    "\n",
    "if args.o1 is None:\n",
    "    args.o1 = \"./kingdom_summary.csv\"\n",
    "else\n",
    "    args.o1 = args.o1\n",
    "\n",
    "if args.o2 is None:\n",
    "    args.o2 = \"./species_summary.csv\"\n",
    "else\n",
    "    args.o2 = args.o2\n",
    "\n",
    "if args.o3 is None:\n",
    "    args.o3 = \"./Chunk_summary_stats.csv\"\n",
    "else\n",
    "    args.o3 = args.o3\n",
    "  \n",
    "    "
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "id": "f655940d-06fe-4eb3-8045-0bc3bfb69f84",
   "metadata": {},
   "outputs": [],
   "source": [
    "def pre_processing(df,method_name):\n",
    "\n",
    "    R1_prior = (df['qseqid'].str.endswith('/1')).sum()\n",
    "    R2_prior = (df['qseqid'].str.endswith('/2')).sum()\n",
    "    reads_prior = df.shape[0]\n",
    "    mean_hits_perR1 = df[df['qseqid'].str.endswith('/1')].groupby('qseqid').size().mean()\n",
    "    median_hits_perR1 = df[df['qseqid'].str.endswith('/1')].groupby('qseqid').size().median()\n",
    "    std_hits_perR1 = df[df['qseqid'].str.endswith('/1')].groupby('qseqid').size().std()\n",
    "    mean_hits_perR2 = df[df['qseqid'].str.endswith('/2')].groupby('qseqid').size().mean()\n",
    "    median_hits_perR2 = df[df['qseqid'].str.endswith('/2')].groupby('qseqid').size().median()\n",
    "    std_hits_perR2 = df[df['qseqid'].str.endswith('/2')].groupby('qseqid').size().std()\n",
    "\n",
    "    df_post = df[df.sskingdoms != '0']\n",
    "    R1_post_king = (df_post['qseqid'].str.endswith('/1')).sum()\n",
    "    R2_post_king = (df_post['qseqid'].str.endswith('/2')).sum()\n",
    "    reads_post_king = df_post.shape[0]\n",
    "    mean_hits_perR1_post_king = df_post[df_post['qseqid'].str.endswith('/1')].groupby('qseqid').size().mean()\n",
    "    median_hits_perR1_post_king = df_post[df_post['qseqid'].str.endswith('/1')].groupby('qseqid').size().median()\n",
    "    std_hits_perR1_post_king = df_post[df_post['qseqid'].str.endswith('/1')].groupby('qseqid').size().std()\n",
    "    mean_hits_perR2_post_king = df_post[df_post['qseqid'].str.endswith('/2')].groupby('qseqid').size().mean()\n",
    "    median_hits_perR2_post_king = df_post[df_post['qseqid'].str.endswith('/2')].groupby('qseqid').size().median()\n",
    "    std_hits_perR2_post_king = df_post[df_post['qseqid'].str.endswith('/2')].groupby('qseqid').size().std()\n",
    "\n",
    "    summaryStats_df = pd.DataFrame({\n",
    "        \"nR1_prior\": [R1_prior],\n",
    "        \"nR2_prior\": [R2_prior],\n",
    "        \"nreads_prior\": [reads_prior],\n",
    "        \"nR1_post_king\": [R1_post_king],\n",
    "        \"nR2_post_king\": [R2_post_king],\n",
    "        \"nReads_post_king\": [reads_post_king],\n",
    "        \"mean_hits_perR1\": [mean_hits_perR1],\n",
    "        \"median_hits_perR1\":[median_hits_perR1],\n",
    "        \"std_hits_perR1\": [std_hits_perR1],\n",
    "        \"mean_hits_perR2\": [mean_hits_perR2],\n",
    "        \"median_hits_perR2\":[median_hits_perR2],\n",
    "        \"std_hits_perR2\": [std_hits_perR2],\n",
    "        \"mean_hits_perR1_post_king\": [mean_hits_perR1_post_king],\n",
    "        \"median_hits_perR1_post_king\": [median_hits_perR1_post_king],\n",
    "        \"std_hits_perR1_post_king\": [std_hits_perR1_post_king],\n",
    "        \"mean_hits_perR2_post_king\": [mean_hits_perR2_post_king],\n",
    "        \"median_hits_perR2_post_king\": [median_hits_perR2_post_king],\n",
    "        \"std_hits_perR2_post_king\": [std_hits_perR2_post_king],\n",
    "        \"method\": method_name\n",
    "})\n",
    "    \n",
    "    df_summary = df.groupby(['sscinames','sskingdoms']).size().reset_index()\n",
    "    df_summary = df_summary.rename(columns={df_summary.columns[2]: 'count'})\n",
    "\n",
    "    df_kingdom = df_summary.groupby(['sskingdoms']).sum('count').reset_index()\n",
    "    df_kingdom['method'] = method_name\n",
    "\n",
    "    #unknown ones, add no additional value in analysis\n",
    "    df_name = df_summary[df_summary.sskingdoms != '0']\n",
    "    #majority of reads have only low number of hits, which is probably not as interesting\n",
    "    df_name = df_name[df_name['count'] >= 10]\n",
    "    df_name['method'] = method_name\n",
    "\n",
    "    return df_kingdom, df_name, summaryStats_df"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "id": "1777b040-af8c-44e9-a3e6-254717732528",
   "metadata": {},
   "outputs": [],
   "source": [
    "#too big not to run in chunks\n",
    "df_c = pd.read_csv(args.f, \n",
    "                 sep='\\t',\n",
    "                 names= [\"qseqid\", \"stitle\", \"evalue\", \"bitscore\", \"staxids\", \"sscinames\",\"sskingdoms\"],\n",
    "                 header=0,\n",
    "                 chunksize=100000)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "id": "576c68b6-2f02-4afc-9f27-df946fed44f3",
   "metadata": {},
   "outputs": [],
   "source": [
    "k_dfs, n_dfs, s_dfs = zip(*[pre_processing(data, args.m) for data in df_c])"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "id": "aab7ce32-8ffa-4c29-83f2-37fedc62eac8",
   "metadata": {},
   "outputs": [],
   "source": [
    "k_all = pd.concat(k_dfs, ignore_index=True)\n",
    "n_all = pd.concat(n_dfs, ignore_index=True)\n",
    "s_all = pd.concat(s_dfs, ignore_index=True)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "id": "b743b093-ef69-4b52-aff6-4b6b7bd52356",
   "metadata": {},
   "outputs": [],
   "source": [
    "k_final = k_all.groupby(['sskingdoms','method']).sum('count').reset_index()\n",
    "n_final = n_all.groupby(['sscinames','sskingdoms','method']).sum('count').reset_index()\n",
    "s_final = s_all"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "id": "8d666ab9-8882-4506-9973-35a9e41951eb",
   "metadata": {},
   "outputs": [],
   "source": [
    "k_final.to_csv(args.o1, index=False)\n",
    "n_final.to_csv(args.o2, index=False)\n",
    "s_final.to_csv(args.o3, index=False)"
   ]
  }
 ],
 "metadata": {
  "kernelspec": {
   "display_name": "Python 3 (ipykernel)",
   "language": "python",
   "name": "python3"
  },
  "language_info": {
   "codemirror_mode": {
    "name": "ipython",
    "version": 3
   },
   "file_extension": ".py",
   "mimetype": "text/x-python",
   "name": "python",
   "nbconvert_exporter": "python",
   "pygments_lexer": "ipython3",
   "version": "3.11.7"
  }
 },
 "nbformat": 4,
 "nbformat_minor": 5
}
