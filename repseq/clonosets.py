import pandas as pd
import numpy as np
import os
import re
import warnings
import copy
import csv
import zlib
from itertools import islice

from ._airr_dataset import prepare_airr_dataset, scan_airr_dataset
from .io import (
    _IMMUNOSEQ_V2_COLUMNS,
    _IMMUNOSEQ_V3_COLUMNS,
    _open_clonoset_text,
    read_clonoset,
)
from .clone_filter import Filter
from .common_functions import get_column_names_from_clonoset, run_parallel_calculation
# import random


CHAIN_VARIANTS = {"TRA": {"TRAD", "TRA"},
                  "TRB": {"TRB"},
                  "TRD": {"TRAD", "TRD"},
                  "TRG": {"TRG"},
                  "TRAD": {"TRA", "TRD", "TRAD"},
                  "TCR": {"TRA", "TRB", "TRG", "TRD", "TRAD"},
                  "IGH": {"IGH"},
                  "IGK": {"IGK", "IGKL"},
                  "IGL": {"IGL", "IGKL"},
                  "IGKL": {"IGL", "IGK"},
                  "BCR": {"IGH", "IGK", "IGL", "IGKL"},
                  "IR": {"IR"}}

def find_all_mixcr_clonosets(folders, chain=None, show_offtarget=True, offtarget_threshold=0.01):
    """
    Find MiXCR clonotype tables exported into one or more folders.

    Args:
        folders (str or list): folder or folders in which to find MiXCR
            exported clonoset tables.
        chain (str, optional): receptor chain to retain.
        show_offtarget (bool): if `False`, remove likely off-target chains.
        offtarget_threshold (float): minimum chain read fraction retained when
            `show_offtarget=False`.

    Returns:
        pd.DataFrame: table with `sample_id`, `chain`, and `filename` columns.
            If filenames include a `mix_id` prefix, such as
            `mix_id.sample_id.clones_TRA.tsv`, the table also includes a
            `mix_id` column.

    """
    if isinstance(folders, str):
        folders = [folders]
    clonosets_dfs = []
    for folder in folders:
        clonosets_dfs.append(find_all_exported_clonosets_in_folder(folder, chain=chain, show_offtarget=show_offtarget, offtarget_threshold=offtarget_threshold))
    clonosets_df = pd.concat(clonosets_dfs)
    if "mix_id" in clonosets_df.columns:
        clonosets_df = clonosets_df[["sample_id", "mix_id", "chain", "filename"]]
        clonosets_df["mix_id"] = clonosets_df["mix_id"].astype(object).where(
            clonosets_df["mix_id"].notna(), None
        )
    return clonosets_df


_IMMUNOSEQ_LOCUS_TO_CHAIN = {
    "tra": "TRA", "tcra": "TRA", "tcralpha": "TRA", "alpha": "TRA",
    "trb": "TRB", "tcrb": "TRB", "tcrbeta": "TRB", "beta": "TRB",
    "trd": "TRD", "tcrd": "TRD", "tcrdelta": "TRD", "delta": "TRD",
    "trg": "TRG", "tcrg": "TRG", "tcrgamma": "TRG", "gamma": "TRG",
    "igh": "IGH", "igheavy": "IGH", "heavy": "IGH",
    "igk": "IGK", "igkappa": "IGK", "kappa": "IGK",
    "igl": "IGL", "iglambda": "IGL", "lambda": "IGL",
}


def _read_immunoseq_sample_metadata(text_file):
    lines = islice(text_file, 50)
    header = next(lines, "")
    delimiter = "\t" if "\t" in header else ","
    columns = [column.strip() for column in next(csv.reader([header], delimiter=delimiter))]
    v2_columns = set(_IMMUNOSEQ_V2_COLUMNS).intersection(columns)
    v3_columns = set(_IMMUNOSEQ_V3_COLUMNS).intersection(columns) - {
        "sample_name", "species", "locus",
    }
    if len(v2_columns) < 2 and len(v3_columns) < 2:
        return None

    positions = {
        re.sub(r"[\s_-]+", "", column.casefold()): i
        for i, column in enumerate(columns)
    }
    sample_index = positions.get("samplename", positions.get("sample"))
    locus_index = positions.get("locus")
    if sample_index is None or locus_index is None:
        return None

    for row in csv.reader(lines, delimiter=delimiter):
        if len(row) <= max(sample_index, locus_index):
            continue
        sample_id = row[sample_index].strip()
        locus = re.sub(r"[\s_-]+", "", row[locus_index].casefold())
        chain = _IMMUNOSEQ_LOCUS_TO_CHAIN.get(locus)
        if sample_id and chain:
            return sample_id, chain
    return None


def find_all_immunoseq_clonosets(folder):
    """Find Adaptive immunoSEQ v2 and v3 clonoset files in a folder.

    Scan .tsv, .txt, .tsv.gz and .txt.gz files directly in the folder. Read at
    most 50 lines per file, including the header. Use the first row with a
    sample name and a recognized locus. Skip unreadable files and files without
    immunoSEQ columns or usable sample metadata.

    Args:
        folder (str or os.PathLike): Folder containing the clonoset exports.

    Returns:
        pd.DataFrame: One row per matching file, with `sample_id`, IMGT
            `chain`, and absolute `filename` columns.
    """
    folder = os.path.abspath(folder)
    records = []
    with os.scandir(folder) as entries:
        for entry in sorted(entries, key=lambda entry: entry.name):
            if not entry.name.lower().endswith((".tsv", ".txt", ".tsv.gz", ".txt.gz")):
                continue
            try:
                if not entry.is_file():
                    continue
                with _open_clonoset_text(entry.path) as text_file:
                    sample_metadata = _read_immunoseq_sample_metadata(text_file)
            except (OSError, EOFError, UnicodeError, csv.Error, zlib.error):
                continue
            if sample_metadata is not None:
                sample_id, chain = sample_metadata
                records.append((sample_id, chain, entry.path))

    return pd.DataFrame(records, columns=["sample_id", "chain", "filename"])


def find_all_exported_clonosets(folders, chain=None, show_offtarget=True, offtarget_threshold=0.01):
    """
    Deprecated alias for `find_all_mixcr_clonosets`.

    Use `find_all_mixcr_clonosets` instead. This alias will be removed in a
    future version.
    """
    warnings.warn(
        "`find_all_exported_clonosets` is deprecated; use "
        "`find_all_mixcr_clonosets` instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    return find_all_mixcr_clonosets(
        folders,
        chain=chain,
        show_offtarget=show_offtarget,
        offtarget_threshold=offtarget_threshold,
    )
   
def find_all_exported_clonosets_in_folder(folder, chain=None, show_offtarget=True, offtarget_threshold=0.01):
    result_columns = ["sample_id", "chain", "filename"]
    if chain is not None:
        if chain.upper() not in CHAIN_VARIANTS:
            chains = ",".join(list(CHAIN_VARIANTS.keys()))
            print(f"ERROR: Unsupported chain name '{chain}'. Possible variants: {chains}")
    
    all_files = os.listdir(folder)
    files = []
    has_mix_id = False
    for f in all_files:
        old_match = re.match(r"(\S+)\.clonotypes\.([A-Z]+)(?:\W\S+)*\.txt(?:\.gz)?$", f)
        if old_match is not None:
            sample_id = old_match.group(1)
            sample_chain = old_match.group(2)
            # print(f"{f}: old_match")
        else:
            new_match = re.match(r"(\S+)\.clones_([A-Z]+)(?:\W\S+)*\.tsv(?:\.gz)?$", f)
            if new_match is not None:
                sample_id = new_match.group(1)
                sample_chain = new_match.group(2)
                # print(f"{f}: new_match")
            else:
                # print(f"{f}: no_match")
                continue

        mix_id = None
        if "." in sample_id:
            mix_id, sample_id = sample_id.split(".", 1)
                
        if chain is None:
            if sample_chain in CHAIN_VARIANTS:
                files.append([sample_id, mix_id, sample_chain, os.path.join(folder, f)])
                has_mix_id = has_mix_id or mix_id is not None
            else:
                continue
        else:
            if sample_chain not in CHAIN_VARIANTS[chain.upper()]:
                continue
            files.append([sample_id, mix_id, sample_chain, os.path.join(folder, f)])
            has_mix_id = has_mix_id or mix_id is not None

    if has_mix_id:
        result_columns = ["sample_id", "mix_id", "chain", "filename"]
    else:
        files = [file[:1] + file[2:] for file in files]
        
    files_df = pd.DataFrame(files, columns=result_columns)
    if not show_offtarget:
        files_df = remove_non_target_clonosets_from_files_df(files_df, threshold=offtarget_threshold)

    return files_df

def remove_non_target_clonosets_from_files_df(files_df, threshold=0.01):
    columns = files_df.columns
    sample_counts = files_df.sample_id.value_counts()
    files_df["read_count"] = 1
    files_df["total_read_count"] = 1
    for sample,count in sample_counts.items():
        if count > 1:
            sample_reads = 0
            for i, r in files_df.loc[files_df.sample_id == sample].iterrows():
                clonoset = read_clonoset(r["filename"])
                colnames = get_column_names_from_clonoset(clonoset)
                clonoset_reads = clonoset[colnames["count_column"]].sum()
                files_df.loc[i,"read_count"] = clonoset_reads
                sample_reads += clonoset_reads
            files_df.loc[files_df.sample_id == sample, "total_read_count"] = sample_reads
    files_df = files_df.loc[files_df.read_count/files_df.total_read_count > threshold]
    return files_df[columns].reset_index(drop=True)


def filter_clonosets_by_sample_list(clonosets_df, samples_list):
    if samples_list is not None:
        clonosets_df = clonosets_df.loc[clonosets_df["sample_id"].isin(samples_list)]
    return clonosets_df


def _pool_clonoset_worker(task):
    sample_id, filename, cl_filter = task
    clonoset = cl_filter.apply(read_clonoset(filename))
    clonoset["sample_id"] = sample_id
    return clonoset


def pool_clonotypes_from_clonosets_df(clonosets_df, cl_filter=None, cpu=None):
    """Pool filtered clonosets; cpu controls parallel sample workers."""
    
    if cl_filter is None:
        cl_filter = Filter()
    
    tasks = [
        (row["sample_id"], row["filename"], copy.copy(cl_filter))
        for _, row in clonosets_df.iterrows()
    ]
    clonotypes_dfs = run_parallel_calculation(
        _pool_clonoset_worker, tasks, "Pooling clonotypes",
        object_name="samples", verbose=False, cpu=cpu,
    )

    result_df = pd.concat(clonotypes_dfs).reset_index(drop=True)

    print(f"Pooled {len(result_df)} clonotypes from {len(clonosets_df)} samples")

    return result_df

# class Clonoset:

#     def __init__(self, sample_id, filename, chain) -> None:
#         self.sample_id = sample_id
#         self.filename = filename
#         self.clonoset_df = None
#         self.chain = chain
#         self.cache = None
    
#     def filter(self, cl_filter):
#         return cl_filter.apply(self)
    
#     def save_to_file(self, filename, cl_filter=None, verbose=True):
#         if cl_filter is not None:
#             df = self.filter(cl_filter=cl_filter)
#         else:
#             df = self.clonoset_df
#         df.to_csv(filename, sep="\t", index=False)
#         if verbose:
#             print(f"Clonoset {self.sample_id} saved to: {filename}")


# class Clonosets:

#     def __init__(self, sample_df) -> None:
#         self.sample_df = sample_df



# def get_clonoset_stats_from_df(clonosets_df):
#     results = []
#     columns = ["sample_id", "clones", "clones_func","clones_func_singletons", "clones_func_non_singletons", "reads", "reads_func", "umi", "umi_func"]
    
#     samples_total = len(clonosets_df)
#     samples_done = 0
#     program_name = "Clonoset stats"
#     print_progress_bar(samples_done, samples_total, program_name=program_name)
    
#     for i,r in clonosets_df.iterrows():
#         sample_id = r["sample_id"]
#         filename = r["filename"]
#         clonoset = read_mixcr_clonoset(filename)
#         colnames = get_column_names_from_clonoset(clonoset)
#         count_column = colnames["count_column"]
#         umi_column = colnames["umi_column"]
                
#         # all stats
#         clones_num = len(clonoset)
#         read_num = clonoset[count_column].sum()
#         umi_count = None
#         if colnames["umi"] is not None:
#             umi_count = clonoset[umi_column].sum()
        
#         # stats for functional clones
#         clonoset = filter_nonfunctional_clones(clonoset, colnames=colnames)
#         func_clones_num = len(clonoset)
#         func_read_num = clonoset[count_column].sum()
#         func_umi_count = None
#         if colnames["umi"] is not None:
#             func_umi_count = clonoset[umi_column].sum()
#             func_singletons = len(clonoset.loc[clonoset[umi_column] == 1])
#         else:
#             func_singletons = len(clonoset.loc[clonoset[count_column] == 1])
#         results.append([sample_id, clones_num, func_clones_num, func_singletons, func_clones_num-func_singletons, read_num, func_read_num, umi_count, func_umi_count])
#         samples_done += 1
#         print_progress_bar(samples_done, samples_total, program_name=program_name)
        
#     return pd.DataFrame(results, columns=columns)





# def filter_nonfunctional_clones(clonoset_in, colnames=None):
#     clonoset = clonoset_in.copy()
#     if colnames is None:
#         colnames = get_column_names_from_clonoset(clonoset)
#     clonoset = clonoset.loc[~clonoset[colnames["cdr3aa_column"]].str.contains("\*|_", na=False)]
#     # clonoset = clonoset.loc[clonoset[colnames["cdr3aa_column"]] != ""]
#     return clonoset





# def get_clonoset_stats(folders, samples_list=None, chain=None):
#     clonosets_df = find_all_exported_clonosets(folders, chain=chain)
#     clonosets_df = filter_clonosets_by_sample_list(clonosets_df, samples_list)
#     # print(clonosets_df)
#     stats = get_clonoset_stats_from_df(clonosets_df)
#     return stats






# def downsample_clonoset(clonoset, downsample_size, seed=None, by_umi=False, colnames=None):
#     clonoset= clonoset.copy()
#     if seed is not None:
#         random.seed(seed)
#     if colnames is None:
#         colnames = get_column_names_from_clonoset(clonoset)
#     count_column, fraction_column = decide_count_and_frac_columns(colnames, by_umi)
            
#     total_count = int(clonoset[count_column].sum())
    
#     if total_count < downsample_size:
#         return f"total count {total_count} is less than downsample size {downsample_size}"
#     elif total_count == downsample_size:
#         clonoset = recount_fractions_for_clonoset(clonoset, colnames=colnames)
#         return clonoset

#     sample = sorted(random.sample(range(total_count), downsample_size))
#     curr_sum = 0
#     i = 0
#     new_counts_dict = {}
#     for index,r in clonoset.iterrows():
#         curr_sum+=r[count_column]
#         new_count = 0
#         if i == downsample_size:
#             break
#         while(sample[i]<curr_sum):
#             new_count+=1
#             i+=1
#             if i == downsample_size:
#                 break
#         if new_count > 0:
#             new_counts_dict[index]=new_count
#     (indices,counts) = zip(*new_counts_dict.items())
#     clonoset = clonoset.loc[clonoset.index.isin(indices)]
#     clonoset[count_column] = counts
    
#     clonoset = recount_fractions_for_clonoset(clonoset, colnames=colnames)
    
#     return clonoset.reset_index(drop=True)

# def take_top_clonotypes_in_clonoset(clonoset, top, only_functional=True, mix_tails=True, seed=None, by_umi=False, colnames=None):
#     clonoset= clonoset.copy()
#     if only_functional:
#         clonoset=filter_nonfunctional_clones(clonoset)
        
#     if mix_tails:
#         clonoset=clonoset.sample(frac=1, random_state=seed) #shuffle
    
#     if colnames is None:
#         colnames = get_column_names_from_clonoset(clonoset)
    
#     count_column, fraction_column = decide_count_and_frac_columns(colnames, by_umi)

#     clonoset=clonoset.sort_values(by=count_column, ascending=False)
    
#     if top > len(clonoset):
#         print(f"Warning! Clonoset size - {len(clonoset)} - is less than required top - {top}")
#     if top > 0:
#         clonoset=clonoset.iloc[:top]
#     clonoset = recount_fractions_for_clonoset(clonoset)
    
#     return clonoset

# def recount_fractions_for_clonoset(clonoset, colnames=None):
#     clonoset = clonoset.copy()

#     if colnames is None:
#         colnames = get_column_names_from_clonoset(clonoset)
#     count_column = colnames["count_column"]
#     fraction_column = colnames["fraction_column"]
#     umi_column = colnames["umi_column"]
#     umi_fraction_column = colnames["umi_fraction_column"]

#     clonoset[fraction_column] = clonoset[count_column]/clonoset[count_column].sum()
#     if colnames["umi"]:
#         clonoset[umi_fraction_column] = clonoset[umi_column]/clonoset[umi_column].sum()
#     return clonoset




# def pool_clonotypes_from_clonosets_df_old(clonosets_df, samples_list=None, top=None, downsample=None, only_functional=True, by_umi=False, exclude_singletons=False, seed=None, rename_columns_for_clustering=False):
    
#     clonosets_df = filter_clonosets_by_sample_list(clonosets_df, samples_list)
    
#     clonotypes_dfs = []
    
#     for index, row in clonosets_df.iterrows():
#         sample_id = row["sample_id"]
#         filename = row["filename"]
#         clonoset=read_mixcr_clonoset(filename)
#         colnames = get_column_names_from_clonoset(clonoset)
#         if only_functional:
#             clonoset = filter_nonfunctional_clones(clonoset, colnames=colnames)
        
#         count_column, fraction_column = decide_count_and_frac_columns(colnames, by_umi)
#         if exclude_singletons:
#             clonoset = clonoset.loc[clonoset[count_column] > 1]
        
#         clonoset_size = clonoset[count_column].sum()
#         if downsample is not None:
#             if downsample > clonoset_size:
#                 raise(ValueError, f"Downsample size ({downsample}) exceeds the clonoset size ({clonoset_size})")
#             clonoset = downsample_clonoset(clonoset, downsample, seed=seed, by_umi=by_umi)
#         clonoset = recount_fractions_for_clonoset(clonoset, colnames=colnames)

#         if rename_columns_for_clustering:
#             clonoset = clonoset.rename(columns={colnames["v_column"]: "v",
#                                     colnames["j_column"]: "j",
#                                     colnames["cdr3aa_column"]: "cdr3aa",
#                                     colnames["cdr3nt_column"]: "cdr3nt",
#                                     colnames["fraction_column"]:"freq",
#                                     colnames["count_column"]: "count"})

#         clonoset["sample_id"] = sample_id
#         clonotypes_dfs.append(clonoset)
#     result_df = pd.concat(clonotypes_dfs).reset_index(drop=True)
#     clonotypes_number = len(result_df)
#     samples_number = len(result_df["sample_id"].unique())
#     print(f"Pooled {clonotypes_number} clonotypes from {samples_number} samples")
#     return result_df



##################### unchecked functions ########################



    
# dirty
# def pool_clonosets(folders, samples_list=None, only_functional=False):
#     clonosets_df = find_all_exported_clonosets(folders)
#     clonosets_df = filter_clonosets_by_sample_list(clonosets_df, samples_list)
#     samples = len(clonosets_df)
#     clonosets = []
#     for i,r in clonosets_df.iterrows():
#         sample_id = r["sample_id"]
#         filename = r["filename"]
#         clonoset = pd.read_csv(filename, sep="\t")
#         if only_functional:
#             clonoset = filter_nonfunctional_clones(clonoset)
#             clonoset = recount_fractions_for_clonoset(clonoset)
#         clonoset["sample_id"] = sample_id
#         clonosets.append(clonoset)
#     pooled_clonoset = pd.concat(clonosets).reset_index(drop=True)
#     total_clones = len(pooled_clonoset)
#     print(f"Pooled {total_clones} clones from {samples} samples")
#     return pooled_clonoset





# dirty
# def convert_mixcr_clonoset(filename, output_filename, filter_nonfunctional=False, by_umi=True):
#     m_clonoset = read_mixcr_clonoset(filename)
#     count_column, freq_column = None, None
#     if "cloneCount" in m_clonoset.columns and "cloneFraction" in m_clonoset.columns:
#         count_column = "cloneCount"
#         freq_column = "cloneFraction"
#     elif "readCount" in m_clonoset.columns and "readFraction" in m_clonoset.columns:
#         count_column = "readCount"
#         freq_column = "readFraction"
#     if by_umi:
#         if "uniqueMoleculeCount" in m_clonoset.columns and "uniqueMoleculeFraction" in m_clonoset.columns:
#             count_column = "uniqueMoleculeCount"
#             freq_column = "uniqueMoleculeFraction"
#         elif "uniqueUMICount" in m_clonoset.columns and "uniqueUMIFraction" in m_clonoset.columns:
#             count_column = "uniqueUMICount"
#             freq_column = "uniqueUMIFraction"
#     if count_column is None:
#         raise KeyError(f"No count column in file {filename}")
    
    
#     m_clonoset = m_clonoset.rename(columns={count_column:"count",
#                                             freq_column:"freq",
#                                             "nSeqCDR3": "cdr3nt",
#                                             "aaSeqCDR3": "cdr3aa"})
#     m_clonoset["v"] = m_clonoset["allVHitsWithScore"].apply(lambda x: extract_segment(x))
#     m_clonoset["d"] = m_clonoset["allDHitsWithScore"].apply(lambda x: extract_segment(x))
#     m_clonoset["j"] = m_clonoset["allJHitsWithScore"].apply(lambda x: extract_segment(x))
#     m_clonoset["VEnd"] = m_clonoset["refPoints"].apply(lambda x: extract_refpoint_position(x, 11, minus=True))
#     m_clonoset["DStart"] = m_clonoset["refPoints"].apply(lambda x: extract_refpoint_position(x, 12, minus=False))
#     m_clonoset["DEnd"] = m_clonoset["refPoints"].apply(lambda x: extract_refpoint_position(x, 15, minus=True))
#     m_clonoset["JStart"] = m_clonoset["refPoints"].apply(lambda x: extract_refpoint_position(x, 16, minus=False))
#     v_clonoset = m_clonoset.sort_values(by="count", ascending=False).reset_index(drop=True)[["count", "freq", "cdr3nt", "cdr3aa", "v", "d", "j", "VEnd", "DStart", "DEnd", "JStart"]]
#     v_clonoset.to_csv(output_filename, index=False, sep = "\t")
#     return

# dirty
# def convert_mixcr_to_vdjtools(file_list, output_folder, filter_nonfunctional=False, by_umi=True):
#     metadata_list = []
#     for f in file_list:
#         basename = os.path.splitext(os.path.basename(f))[0]
#         sample_id = basename.split(".")[0]
#         new_filename = f"vdjtools.{sample_id}.txt"
#         new_path = os.path.join(output_folder, new_filename)
#         convert_mixcr_clonoset(f, new_path, filter_nonfunctional=filter_nonfunctional, by_umi=by_umi)
#         metadata_list.append([new_filename, sample_id])
#     metadata_filename = os.path.join(output_folder, "metadata.txt")
#     metadata = pd.DataFrame(metadata_list, columns=["#file.name", "sample.id"])
#     metadata.to_csv(metadata_filename, index=False, sep="\t")


def annotate_clonotypes_with_vdjdb(clonotypes_df, drop_method=True, drop_meta=True, drop_cdr3fix=True):
    """
    Uses entries from VDJdb database to annotate the clonotypes with the same V, J, and CDR3. In case of several matches,
    the one with the highest vdjdb score is used.

    Args:
        clonotypes_df (pd.DataFrame): A dataframe containing clonotypes. For instance, it can be made with 
            `pool_clonotypes_from_clonosets_df` function from the Clustering module. 
        drop_method (bool): if `True`, `Method` column is excluded from the annotation
        drop_meta (bool): if `True`, `Meta` column is excluded from the annotation
        drop_cdr3fix (bool): if `True`, `CDR3fix` column is excluded from the annotation
    
    Returns:
        annotated_clonotypes (pd.DataFrame): annotated clonotypes_df
    """
    clonotypes_df_copy = clonotypes_df.copy()
    vdjdb_whole = vdjdb(vdjdb_dataset=None, drop_method=drop_method, drop_meta=drop_meta, drop_cdr3fix=drop_cdr3fix)
    vdjdb_whole = vdjdb_whole.sort_values(by='score', ascending=False).drop_duplicates(subset=['v', 'j', 'cdr3aa', 'epitope', 'epitope_gene', 'epitope_species'])
    annotated_clonotypes = pd.merge(clonotypes_df_copy, vdjdb_whole, on=['cdr3aa', 'v', 'j'], how='left')
    return annotated_clonotypes
