#!/usr/bin/env python3

# Written by Anan Ibrahim and released under the MIT license.
# See git repository (https://github.com/paleobiotechnology/AMPcombi) for full license text.
# Date: March 2024
# Version: 0.1.1

# Required modules
import sys
import os
import pandas as pd
import numpy as np
import argparse
import re

tool_version = "0.1.1"
#########################################
# TOP LEVEL: AMPCOMBI
#########################################
parser = argparse.ArgumentParser(prog = 'merge_taxonomy', formatter_class=argparse.RawDescriptionHelpFormatter,
                                usage='%(prog)s [options]',
                                description=('''\
    .............................................................................
                                    *merge_taxonomy*
    .............................................................................
                This script merges all three funcscan workflows with
    MMseqs2 taxonomy results. This is done in three submodules that can be
    activated seperately.
    .............................................................................'''),
                                epilog='''Thank you for running taxonomy_merge!''',
                                add_help=True)
parser.add_argument('--version', action='version', version='merge_taxonomy ' + tool_version)

#########################################
# SUBPARSERS
#########################################
subparsers = parser.add_subparsers(required=True)

#########################################
# SUBPARSER: AMPCOMBI
#########################################
ampcombi_parser = subparsers.add_parser('ampcombi_taxa')

ampcombi_parser.add_argument("--ampcombi", dest="amp", nargs='?', help="Enter the path to the ampcombi_complete_summary.tsv' \n (default: %(default)s)",
                    type=str, default='ampcombi_complete_summary.csv')
ampcombi_parser.add_argument("--taxonomy", dest="taxa1", nargs='+', help="Enter the list of taxonomy files for all samples. ")

#########################################
# SUBPARSER: COMBGC
#########################################
combgc_parser = subparsers.add_parser('combgc_taxa')

combgc_parser.add_argument("--combgc", dest="bgc", nargs='?', help="Enter the path to the combgc_complete_summary.tsv' \n (default: %(default)s)",
                    type=str, default='combgc_complete_summary.csv')
combgc_parser.add_argument("--taxonomy", dest="taxa2", nargs='+', help="Enter the list of taxonomy files for all samples. ")

#########################################
# SUBPARSER: HAMRONIZATION
#########################################
hamronization_parser = subparsers.add_parser('hamronization_taxa')

hamronization_parser.add_argument("--hamronization", dest="arg", nargs='?', help="Enter the path to the hamronization_complete_summary.tsv' \n (default: %(default)s)",
                    type=str, default='hamronization_complete_summary.csv')
hamronization_parser.add_argument("--taxonomy", dest="taxa3",nargs='+', help="Enter the list of taxonomy files for all samples. ")

#########################################
# TAXONOMY
#########################################
def reformat_mmseqs_taxonomy(mmseqs_taxonomy):
    """_summary_
    Reformats the taxonomy files and joins them in a list to be passed on to the tools functions
    Note: Every database from MMseqs outputs a different number of columns. Only the first 4 and last 2 columns are constant
            and the most important.

    Args:
        mmseqs_taxonomy (tsv): mmseqs output file per sample

    Returns:
        data frame: reformatted tables
    """
    col_numbers = pd.read_csv(mmseqs_taxonomy, sep='\t', header=None, nrows=1).shape[1]
    selected_cols_numbers = [0, 1, 2, 3, col_numbers - 1]
    mmseqs2_df = pd.read_csv(mmseqs_taxonomy,
                                sep='\t',
                                header=None,
                                usecols= selected_cols_numbers,
                                names=['contig_id', 'taxid', 'rank_label', 'scientific_name', 'mmseqs_lineage_contig'],
                                dtype={'contig_id': str, 'taxid': str})
    mmseqs2_df['mmseqs_lineage_contig'].unique()
    # convert any classification that has Eukaryota/root to NaN as funcscan targets bacteria ONLY **
    for i, row in mmseqs2_df.iterrows():
        lineage = str(row['mmseqs_lineage_contig'])
        if 'Eukaryota' in lineage or 'root' in lineage:
            mmseqs2_df.at[i, 'mmseqs_lineage_contig'] = np.nan
    # insert the sample name in the first column according to the file basename
    file_basename = os.path.basename(mmseqs_taxonomy)
    filename = os.path.splitext(file_basename)[0]
    mmseqs2_df.insert(0, 'sample_id', filename)
    return mmseqs2_df

#########################################
# MERGE
#########################################
# IDs such as "1" must stay strings to match the taxonomy tables
ID_COLUMNS = {column: str for column in ['sample_id', 'contig_id', 'input_file_name', 'input_sequence_id']}

def match_sample(name, samples):
    """Tools name a sample by its ID or by a report file name that starts with it."""
    hits = [sample for sample in samples if name == sample or name.startswith((sample + '.', sample + '_'))]
    return max(hits, key=len, default=None)

def hamronization_contig(row, contigs):
    """Returns the contig of an ARG hit, from the sequence ID that the tool reports."""
    sequence_id = str(row['contig_id'])
    if row['analysis_software_name'] == 'deeparg':  # protein ID: <contig>_<gene number>
        return re.sub(r'_\d+$', '', sequence_id)
    if row['analysis_software_name'] == 'fargene':  # <FASTA file name>_<contig>_seq<number>_<number>
        parts = re.sub(r'_seq\d+_\d+$', '', sequence_id).split('_')
        suffixes = ('_'.join(parts[i:]) for i in range(len(parts)))
        return next((suffix for suffix in suffixes if suffix in contigs), None)
    return sequence_id

def merge_taxonomy(tool_df, taxa_files, to_contig=lambda row, contigs: str(row['contig_id'])):
    """Adds taxonomy to a tool table, matching sample and contig exactly. Keeps one row per tool row."""
    taxa_df = pd.concat([reformat_mmseqs_taxonomy(file) for file in taxa_files])
    contigs = taxa_df.groupby('sample_id')['contig_id'].agg(set).to_dict()
    taxa_df = taxa_df.rename(columns={'sample_id': 'sample_id_taxa', 'contig_id': 'contig_id_taxa'})

    samples = [match_sample(str(name), contigs) for name in tool_df['sample_id']]
    keyed_df = tool_df.assign(
        sample_id_taxa=samples,
        contig_id_taxa=[to_contig(row, contigs.get(sample, set())) for (_, row), sample in zip(tool_df.iterrows(), samples)],
    )
    merged_df = keyed_df.merge(taxa_df, on=['sample_id_taxa', 'contig_id_taxa'], how='left')
    merged_df.loc[merged_df['taxid'].isna(), ['sample_id_taxa', 'contig_id_taxa']] = np.nan
    return merged_df

#########################################
# FUNCTION: AMPCOMBI
#########################################
def ampcombi_taxa(args):
    """_summary_
    Merges AMPcombi tool output with taxonomy information.

    Parameters:
    ----------
    args:
        Contains arguments for AMPcombi file path (`amp`) and list of taxonomy file paths (`taxa1`).

    Outputs:
    -------
    Creates a file named `ampcombi_complete_summary_taxonomy.tsv` containing the merged results.
    """
    tool_df = pd.read_csv(args.amp, sep='\t', dtype=ID_COLUMNS)
    merged_df = merge_taxonomy(tool_df, args.taxa1).drop(columns=['sample_id_taxa', 'contig_id_taxa'])

    # write to file
    merged_df.to_csv('ampcombi_complete_summary_taxonomy.tsv', sep='\t', index=False)

#########################################
# FUNCTION: COMBGC
#########################################
def combgc_taxa(args):
    """_summary_

    Merges comBGC tool output with taxonomy information.

    Parameters:
    ----------
    args:
        Contains arguments for comBGC file path (`bgc`) and list of taxonomy file paths (`taxa2`).

    Outputs:
    -------
    Creates a file named `combgc_complete_summary_taxonomy.tsv` containing the merged results.
    """
    tool_df = pd.read_csv(args.bgc, sep='\t', dtype=ID_COLUMNS)
    # make sure 1st and 2nd column have the same column labels
    tool_df.rename(columns={tool_df.columns[0]: 'sample_id', tool_df.columns[1]: 'contig_id'}, inplace=True)
    merged_df = merge_taxonomy(tool_df, args.taxa2).drop(columns=['sample_id_taxa', 'contig_id_taxa'])

    # write to file
    merged_df.to_csv('combgc_complete_summary_taxonomy.tsv', sep='\t', index=False)

#########################################
# FUNCTION: HAMRONIZATION
#########################################
def hamronization_taxa(args):
    """_summary_
    Merges hAMRonization tool output with taxonomy information.

    Parameters:
    ----------
    args:
        Contains arguments for hamronization file path (`arg`) and list of taxonomy file paths (`taxa2`).

    Outputs:
    -------
    Creates a file named `hamronization_complete_summary_taxonomy.tsv` containing the merged results.
    """
    tool_df = pd.read_csv(args.arg, sep='\t', dtype=ID_COLUMNS)
    # rename the columns
    tool_df.rename(columns={'input_file_name':'sample_id', 'input_sequence_id':'contig_id'}, inplace=True)
    # reorder the columns
    new_order = ['sample_id', 'contig_id'] + [col for col in tool_df.columns if col not in ['sample_id', 'contig_id']]
    tool_df = tool_df.reindex(columns=new_order)
    merged_df_final = merge_taxonomy(tool_df, args.taxa3, hamronization_contig)

    # write to file
    merged_df_final.to_csv('hamronization_complete_summary_taxonomy.tsv', sep='\t', index=False)

#########################################
# SUBPARSERS: DEFAULT
#########################################
ampcombi_parser.set_defaults(func=ampcombi_taxa)
combgc_parser.set_defaults(func=combgc_taxa)
hamronization_parser.set_defaults(func=hamronization_taxa)

if __name__ == '__main__':
    args = parser.parse_args()
    args.func(args)  # call the default function
