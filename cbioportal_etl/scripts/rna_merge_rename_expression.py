#!/usr/bin/env python3
"""Merge rsem gene outputs for cBio usage.

Converts to wide-format
Replace BS ID with cBio ID
Repeat gene names merge to take highest mean expression
Final result also z scored across cohort as log2(FPKM + 1) or as log2(TPM + 1)
"""

import argparse
import concurrent.futures
import io
import json
import logging
import multiprocessing as mp
import os
import tarfile
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from cbioportal_etl.scripts.resolve_config_paths import resolve_config_paths

# Per-worker globals (set once per process by _init_worker)
_REF_INDEX = None
_EXPR = None
_RSEM_DIR = None
_W = {}  # set in the parent before the pool forks


def _init_worker(ref_index: pd.Index, expr_type: str, rsem_dir: Path) -> None:
    global _REF_INDEX, _EXPR, _RSEM_DIR
    _REF_INDEX, _EXPR, _RSEM_DIR = ref_index, expr_type, rsem_dir


def load_rsem_file(rsem_file: str) -> np.ndarray | None:
    """Read one RSEM file; return the expression column as float32 aligned to the reference gene index."""
    logger = logging.getLogger(__name__)
    try:
        s: pd.Series = pd.read_csv(
            _RSEM_DIR / rsem_file,
            sep="\t",
            index_col="gene_id",
            usecols=["gene_id", _EXPR],
            dtype={_EXPR: np.float32},
        )[_EXPR]
        if not s.index.equals(_REF_INDEX):
            s = s[~s.index.duplicated()].reindex(_REF_INDEX)
        return s.to_numpy(dtype=np.float32)
    except Exception as e:
        fail_msg: str = f"Failed to process {rsem_file} with error {e}"
        logger.exception(fail_msg)
        return None


def rsem_id_to_gene_sym(gene_ids: pd.Index) -> np.ndarray:
    """Convert RSEM row IDs to just gene symbols.

    Example: 'ENSG000_TP53' -> 'TP53'
    """
    return pd.Series(np.asarray(gene_ids)).str.split("_", n=1).str[1].to_numpy()


def dedupe_by_max(symbols: np.ndarray, mean_expr: np.ndarray) -> np.ndarray:
    """Row positions to keep: one per symbol (highest mean), ordered by descending mean."""
    tmp: pd.DataFrame = pd.DataFrame({"sym": symbols, "m": mean_expr})
    tmp = tmp.sort_values("m", ascending=False, kind="stable").drop_duplicates("sym", keep="first")
    return tmp.index.to_numpy()


def zscore_rows(a: np.ndarray, block: int = 4096) -> np.ndarray:
    """Row-wise z-score (ddof=0, NaN-aware). NaN / zero-variance results become 0.

    Block limits number of genes processed at once to reduce memory usage
    """
    out = np.empty(a.shape, dtype=np.float32)
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for s in range(0, a.shape[0], block):
            x = a[s:s + block]
            if np.isnan(x).any():
                mu = np.nanmean(x, axis=1, keepdims=True, dtype=np.float64)
                sd = np.nanstd(x, axis=1, keepdims=True, dtype=np.float64)
            else:
                mu = x.mean(axis=1, keepdims=True, dtype=np.float64)
                sd = x.std(axis=1, keepdims=True, dtype=np.float64)
            sd[sd == 0] = np.inf  # zero variance -> 0
            z = out[s:s + block]
            np.subtract(x, mu, out=z, casting="same_kind")
            z /= sd
            z[np.isnan(z)] = 0
    return out


def load_healthy_stats(archive_path: str, expr_type: str, needed_keys: set) -> dict:
    """Load healthy references for experiment types found in dataset.

    Return {key: (mean Series, std Series)} indexed by Hugo symbol, for needed references only.
    """
    logger = logging.getLogger(__name__)
    stats_by_key = {}
    if not needed_keys:
        return stats_by_key
    with tarfile.open(archive_path, "r:gz") as tar:
        for member in tar:  # iterate lazily instead of getmembers()
            if not member.isfile():
                continue
            name = Path(member.name).name
            if not name.endswith(f"_{expr_type}.tsv"):
                continue
            key = name.replace(f"_log_{expr_type}.tsv", "") + f"_{expr_type}"
            if key not in needed_keys:
                continue
            file_obj = tar.extractfile(member)
            if not file_obj:
                continue
            info_ref = f"Loading healthy reference {key}"
            logger.info(info_ref)
            ref_df = pd.read_csv(io.TextIOWrapper(file_obj), sep="\t", index_col=0)
            symbols: np.ndarray = rsem_id_to_gene_sym(ref_df.index)
            keep: np.ndarray = dedupe_by_max(symbols, ref_df.mean(axis=1).to_numpy())
            sub: pd.DataFrame = ref_df.iloc[keep]
            idx = pd.Index(symbols[keep])
            mu, sd = sub.mean(axis=1), sub.std(axis=1)
            mu.index, sd.index = idx, idx
            stats_by_key[key] = (mu, sd)
            del ref_df, sub
            if len(stats_by_key) == len(needed_keys):
                break
    return stats_by_key


def _fmt_chunk(span: tuple[int, int]) -> str:
    """Format a chunk of the matrix for one project, returning a string to write to file."""
    s, e = span
    rows, cols, mat = _W["rows"], _W["cols"], _W["mat"]
    # If rows is None, we are writing all rows; otherwise, we are writing only the specified subset of rows.
    if rows is None:
        block = mat[s:e][:, cols]
        g = _W["genes"][s:e]
    else:
        r = rows[s:e]
        block = mat[np.ix_(r, cols)]
        g = _W["genes"][r]
    return pd.DataFrame(block, index=g).to_csv(
        sep="\t", header=False, float_format=_W["ff"]
    )


def write_projects(mat: np.ndarray,
                   genes: pd.Index,
                   project_samples: dict[str, list[str]],
                   col_pos: dict[str, int],
                   path_fmt: str,
                   rows: np.ndarray | None = None,
                   float_format: str | None = None,
                   chunk: int = 2000,
                   workers: int | None = None,
                   ) -> None:
    """Write one output file per project, using multiprocessing to format chunks of the matrix."""
    n = mat.shape[0] if rows is None else len(rows)
    spans: list[tuple[int, int]] = [(s, min(s + chunk, n)) for s in range(0, n, chunk)]
    ctx = mp.get_context("fork")
    for project, names in project_samples.items():
        _W.update(mat=mat, genes=genes, rows=rows,
                  cols=np.array([col_pos[x] for x in names]), ff=float_format)
        with ctx.Pool(workers) as pool, open(path_fmt.format(project=project), "w") as fh:
            fh.write("\t".join(["Hugo_Symbol", *names]) + "\n")
            fh.writelines(pool.imap(_fmt_chunk, spans))


def match_type_for(library_type: str | None, default_match_type: str) -> str | None:
    """Return the match type to use for a given library type, or None if no match."""
    key = None if library_type is None else str(library_type).strip().lower()
    if key == "rrna depletion":
        return "totalRNA"
    if key in {"poly-t enrichment", "hybrid selection"}:
        return "polyA"
    return default_match_type if default_match_type != "none" else None


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge rsem gene files using manifest file info.")
    parser.add_argument("-t", "--table", dest="table",
                        help="Table with cbio project, kf bs ids, cbio IDs, and file names")
    parser.add_argument("-r", "--rsem-dir", dest="rsem_dir", help="rsem file directory")
    parser.add_argument("-et", "--expression-type", dest="expression_type",
                        choices=["TPM", "FPKM"], default="TPM",
                        help="Which expression value to use: TPM or FPKM. Default is TPM.")
    parser.add_argument("-sc", "--study-config", dest="study_config", help="cbio study config file.")
    parser.add_argument(
        "-dmt", "--default-match-type", dest="default_match_type",
        choices=["polyA", "totalRNA", "none"], default="none",
        help="Default match type for samples with unknown RNA library type for z-score calculations. "
        "Use 'polyA' or 'totalRNA' to override fallback to intra-cohort z-score.",
    )
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    logger = logging.getLogger(__name__)
    args = parser.parse_args()

    expr: str = args.expression_type
    rsem_dir: Path = Path(args.rsem_dir)
    out_dir: Path = Path("merged_rsem")
    out_dir.mkdir(exist_ok=True, parents=True)

    all_file_meta: pd.DataFrame = pd.read_csv(args.table, sep="\t", dtype={"cbio_sample_name": str})
    rna_subset: pd.DataFrame = all_file_meta[all_file_meta["etl_file_type"] == "rsem"].copy()
    pairs: pd.DataFrame = rna_subset[["file_name", "cbio_sample_name"]].drop_duplicates(subset="cbio_sample_name")
    files: list[str] = pairs["file_name"].tolist()
    samples: list[str] = pairs["cbio_sample_name"].tolist()

    # ---- Load RSEM files into one preallocated float32 matrix (genes x samples) ----
    logger.info("Reading RSEM files...")
    first_file: Path = rsem_dir / files[0]
    ref_index: pd.Index = pd.Index(
        pd.read_csv(first_file, sep="\t", usecols=["gene_id"])["gene_id"],
    )
    # initialize master matrix
    master = np.empty((len(ref_index), len(files)), dtype=np.float32)
    loaded: list[str] = []
    # process files in parallel, each worker has access to the reference index and expression type
    with concurrent.futures.ProcessPoolExecutor(
        initializer=_init_worker, initargs=(ref_index, expr, rsem_dir)
    ) as executor:
        for i, vals in enumerate(executor.map(load_rsem_file, files, chunksize=8), 1):
            if vals is not None:
                master[:, len(loaded)] = vals
                loaded.append(samples[i - 1])
            if i % 50 == 0:
                load_ct: str = f"Loaded {i} files"
                logger.info(load_ct)
    master = master[:, : len(loaded)]
    col_pos = {s: i for i, s in enumerate(loaded)}

    # ---- Collapse duplicate gene symbols (keep highest mean expression) ----
    symbols: np.ndarray = rsem_id_to_gene_sym(ref_index)
    row_mean: np.ndarray = (np.nanmean if np.isnan(master).any() else np.mean)(master, axis=1, dtype=np.float64)
    keep: np.ndarray = dedupe_by_max(symbols, row_mean)
    master: np.ndarray = master[keep]  # contiguous copy of the kept rows only
    genes: pd.Index = pd.Index(symbols[keep], name="Hugo_Symbol")
    del row_mean, keep, symbols

    project_samples: dict[str, list[str]] = {
        proj: [s for s in dict.fromkeys(grp["cbio_sample_name"]) if s in col_pos]
        for proj, grp in rna_subset.groupby("cbio_project", sort=False)
    }

    # ---- Raw expression output ----
    expr_msg: str = f"Outputting {expr} expression results"
    logger.info(expr_msg)
    write_projects(master, genes, project_samples, col_pos,
                   out_dir.as_posix() + "/{project}.rsem_merged." + expr + ".txt")

    # ---- log2(x + 1) in place ----
    master += 1
    np.log2(master, out=master)
    log_master = master

    logger.info("Calculating z-scores...")
    if "etl_experiment_strategy" in rna_subset.columns:
        # sample lists per library type (None == missing)
        groups = {}
        for s, lib in zip(rna_subset["cbio_sample_name"], rna_subset["etl_experiment_strategy"]):
            groups.setdefault(None if pd.isna(lib) else lib, {})[s] = None

        # column positions per library type (only samples that loaded)
        group_cols = {}
        for lib, sample_dict in groups.items():
            names = [s for s in sample_dict if s in col_pos]
            if names:
                group_cols[lib] = np.array([col_pos[s] for s in names])

        # ---- Intra-cohort z-score per library type: always written ----
        intra = np.zeros(log_master.shape, dtype=np.float32)
        for lib, cols in group_cols.items():
            lib_msg = f"Calculating intra-cohort z-score for {lib}"
            logger.info(lib_msg)
            intra[:, cols] = zscore_rows(log_master[:, cols])
        write_projects(
            intra, genes, project_samples, col_pos,
            out_dir.as_posix() + "/{project}.rsem_merged_tumor_only_zscore_" + expr + ".txt",
            float_format="%.4f",
        )
        del intra  # free before the vs-healthy matrix is allocated

        # ---- Tumor vs healthy z-score ----
        NONE_TYPES = {"rnaseq", "rna-seq", "rna seq", "none", "nan", "", "not reported"}
        only_lib = next(iter(groups)) if len(groups) == 1 else "<multiple>"
        all_none = len(groups) == 1 and (
            only_lib is None or str(only_lib).strip().lower() in NONE_TYPES
        )
        skip_vs_healthy = all_none and str(args.default_match_type).strip().lower() in {"none", "", "nan"}

        if skip_vs_healthy:
            skip_msg = ("Skipping output of vs-healthy z-score because values are equivalent to "
            "intra-cohort z-score")
            logger.info(skip_msg)
        else:
            # Load only the healthy references we actually need, reduced to mean/std
            TOOL_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
            with open(args.study_config) as f:
                config_data = resolve_config_paths(json.load(f), TOOL_DIR)
            needed = {
                f"healthy_{mt}_{expr}"
                for mt in (match_type_for(lib, args.default_match_type) for lib in group_cols)
                if mt
            }
            healthy = load_healthy_stats(config_data["rsem_ref"]["archive"], expr, needed)

            out = np.zeros(log_master.shape, dtype=np.float32)
            covered = np.zeros(len(genes), dtype=bool)

            for lib, cols in group_cols.items():
                lib_msg = f"Calculating tumor vs healthy z-score for {lib}"
                logger.info(lib_msg)
                mt = match_type_for(lib, args.default_match_type)
                mt_msg = f"➤ Match type being used: {mt}"
                logger.info(mt_msg)
                ref = healthy.get(f"healthy_{mt}_{expr}") if mt else None

                if ref is not None:
                    mu_s, sd_s = ref
                    pos = np.flatnonzero(genes.isin(mu_s.index))
                    x = log_master[np.ix_(pos, cols)]  # copy, safe to modify in place
                    mu = mu_s.reindex(genes[pos]).to_numpy(np.float32)[:, None]
                    sd = sd_s.reindex(genes[pos]).to_numpy(np.float32)[:, None]
                    with np.errstate(all="ignore"):
                        x -= mu
                        x /= sd
                    x[np.isnan(x)] = 0
                    out[np.ix_(pos, cols)] = x
                    covered[pos] = True
                    del x
                else:
                    no_ref_msg = f"No healthy reference available for {lib} library type, using intra-cohort z-score instead"
                    logger.info(no_ref_msg)
                    # recomputed rather than kept in memory from the step above
                    out[:, cols] = zscore_rows(log_master[:, cols])
                    covered[:] = True

            rows = np.flatnonzero(covered)
            write_projects(
                out, genes, project_samples, col_pos,
                out_dir.as_posix() + "/{project}.rsem_merged_vs_healthy_zscore_" + expr + ".txt",
                rows=rows, float_format="%.4f",
            )

    else:
        no_exp_msg = "No etl_experiment_strategy column found, using intra-cohort z-score"
        logger.info(no_exp_msg)
        z = zscore_rows(log_master)
        write_projects(z, genes, project_samples, col_pos,
                       out_dir.as_posix() + "/{project}.rsem_merged_tumor_only_zscore_" + expr + ".txt",
                       float_format="%.4f")
