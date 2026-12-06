import re

import numpy as np
import scipy.sparse as sp

DPI = 300
TITLE_FONT_SIZE = 10
AXIS_LABELS_FONT_SIZE = 9
AXIS_TICKS_FONT_SIZE = 7
BAR_LABEL_FONT_SIZE = 7


def validate_anndata(adata, required_columns):
    """
    Validates that the required columns exist in the AnnData object's `.obs`.

    Parameters:
        adata (AnnData): Input AnnData object.
        required_columns (list): List of columns required in `adata.obs`.

    Raises:
        ValueError: If any required column is missing.
    """
    for col in required_columns:
        if col not in adata.obs:
            raise ValueError(f"The column '{col}' does not exist in `adata.obs`.")

def validate_response_column(adata, response_col):
    """
    Validates and maps the response column in the AnnData object.

    Parameters:
        adata (AnnData): Input AnnData object.
        response_col (str): Column in `adata.obs` containing response labels.

    Returns:
        None
    """
    # Ensure response values are binary ('R', 'NR', 1, 0)
    valid_labels = {"R", "NR", 1, 0}
    unique_labels = set(adata.obs[response_col].unique())
    if not unique_labels.issubset(valid_labels):
        raise ValueError(
            f"The response column '{response_col}' contains invalid values: {unique_labels - valid_labels}. "
            f"Allowed values are {valid_labels}."
        )

    # Map 'R'/'NR' to 1/0 if necessary
    adata.obs[response_col] = adata.obs[response_col].map({"R": 1, "NR": 0, 1:1, 0:0})
    adata.obs[response_col] = adata.obs[response_col].astype(int)


# ---------------------------------------------------------------------------
# Preprocessing helpers (added for this repo; not part of the original PRECISE code)
# ---------------------------------------------------------------------------

# Gene-name patterns for genes the paper removes ("non-coding, mitochondrial and
# ribosomal genes"). Used only when no gene-type annotation is available. This is an
# approximation: it cannot recognise every pseudogene or lncRNA from its symbol alone.
_EXCLUDE_GENE_PATTERNS = [
    r"^MT-",                                   # mitochondrial genome
    r"^MT(ND|CO|ATP|CYB|RNR)\w*P\d+$",         # mitochondrial pseudogenes
    r"^RP[SL]\d+[AXYL]?\d*$", r"^RPLP\d$",     # cytosolic ribosomal proteins
    r"^RP[SL]\d+[AXY]?\d*P\d+$", r"^RPSAP\d",  # ribosomal pseudogenes
    r"^MRP[SL]\d",                             # mitochondrial ribosomal proteins
    r"^RP\d+-", r"^CT[ABCD]-", r"^KB-", r"^XX(bac|yac)",  # clone-based lncRNA names
    r"^LINC\d", r"^MIR\d", r"^SNHG\d", r"^SNOR[AD]", r"^SCARNA", r"^RNU\d", r"^RNVU",
    r"^RN7S", r"^7SK$", r"^Y_RNA$", r"^VTRNA", r"^LOC\d", r"^FLJ\d", r"^ENSG\d",
    r"-AS\d*$", r"-IT\d+$", r"-OT\d+$", r"-DT$",
]
_EXCLUDE_GENE_RE = re.compile("|".join(_EXCLUDE_GENE_PATTERNS))

# Gene types kept when an annotation column is available. The paper keeps protein-coding
# genes; immune receptor segments are protein-coding in effect, so they are kept too.
_KEEP_GENE_TYPES = {"protein_coding", "IG_C_gene", "IG_D_gene", "IG_J_gene", "IG_V_gene",
                    "TR_C_gene", "TR_D_gene", "TR_J_gene", "TR_V_gene"}
_RIBO_MITO_RE = re.compile(r"^MT-|^RP[SL]\d+[AXYL]?\d*$|^RPLP\d$|^MRP[SL]\d")


def _expressed_fraction(adata):
    X = adata.X
    if sp.issparse(X):
        return np.asarray((X > 0).mean(axis=0)).ravel()
    return (np.asarray(X) > 0).mean(axis=0)


def filter_genes_like_paper(adata, min_cell_fraction=0.03, gene_type_column=None,
                            gene_name_column=None, keep_genes=None, verbose=True):
    """
    Gene filtering following Pinhasi & Yizhak (2025): drop non-coding, mitochondrial and
    ribosomal genes, then keep genes expressed in at least `min_cell_fraction` of cells.

    Parameters
    ----------
    adata : AnnData
    min_cell_fraction : float
        Minimum fraction of cells with non-zero expression (paper: 0.03).
    gene_type_column : str or None
        Column in `adata.var` with GENCODE gene types (e.g. 'feature_type' in CELLxGENE
        files). If given, only protein-coding genes (and IG/TR segments) are kept.
        If None, gene-name patterns are used instead (an approximation).
    gene_name_column : str or None
        Column in `adata.var` holding gene symbols, if `var_names` are not symbols.
    keep_genes : iterable or None
        Exact gene list to use instead of filtering (e.g. the paper's 10,082 melanoma
        genes). Genes missing from `adata` are reported and skipped.

    Returns
    -------
    AnnData
        A filtered copy.
    """
    names = (adata.var[gene_name_column].astype(str) if gene_name_column else adata.var_names.to_series()).values

    if keep_genes is not None:
        keep_genes = set(keep_genes)
        mask = np.isin(names, list(keep_genes))
        if verbose:
            missing = len(keep_genes - set(names))
            print(f"Using supplied gene list: {mask.sum()} of {len(keep_genes)} genes found"
                  + (f" ({missing} missing)." if missing else "."))
        return adata[:, mask].copy()

    if gene_type_column is not None:
        types = adata.var[gene_type_column].astype(str).values
        coding = np.isin(types, list(_KEEP_GENE_TYPES))
        not_ribo_mito = np.array([not _RIBO_MITO_RE.search(n) for n in names])
        type_mask = coding & not_ribo_mito
        how = f"gene type ('{gene_type_column}')"
    else:
        type_mask = np.array([not _EXCLUDE_GENE_RE.search(n) for n in names])
        how = "gene-name patterns (approximate)"

    frac = _expressed_fraction(adata)
    expr_mask = frac >= min_cell_fraction
    mask = type_mask & expr_mask
    if verbose:
        print(f"Gene filter by {how}: {type_mask.sum()} of {adata.n_vars} genes pass; "
              f"{expr_mask.sum()} expressed in >= {min_cell_fraction:.0%} of cells; "
              f"{mask.sum()} kept.")
    return adata[:, mask].copy()


def describe_expression_scale(adata, n_cells=2000, seed=0):
    """
    Report whether `adata.X` looks like raw counts, un-logged TPM/CPM, or log-scaled
    values. Returns one of 'counts', 'linear', 'log'.
    """
    rng = np.random.default_rng(seed)
    idx = np.sort(rng.choice(adata.n_obs, size=min(n_cells, adata.n_obs), replace=False))
    X = adata.X[idx]
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    nz = X[X != 0]
    if nz.size == 0:
        raise ValueError("adata.X has no non-zero values in the sampled cells.")
    integer_frac = float(np.mean(np.isclose(nz, np.round(nz))))
    xmax = float(nz.max())
    if integer_frac > 0.99:  # log-transformed values are essentially never whole numbers
        scale = "counts"
    elif xmax > 50:
        scale = "linear"
    else:
        scale = "log"
    print(f"adata.X: max={xmax:.2f}, integer fraction={integer_frac:.2f} -> looks like '{scale}'.")
    return scale


def normalize_like_paper(adata, target_sum=1e4):
    """
    Bring `adata.X` onto a log scale as in the paper. Raw counts are normalised to
    `target_sum` per cell and log1p-transformed; un-logged TPM/CPM is log1p-transformed;
    data that is already log-scaled is left unchanged. Works in place and returns the
    detected input scale.
    """
    import scanpy as sc

    scale = describe_expression_scale(adata)
    if scale == "counts":
        sc.pp.normalize_total(adata, target_sum=target_sum)
        sc.pp.log1p(adata)
        print(f"Normalised counts to {target_sum:,.0f} per cell and applied log1p.")
    elif scale == "linear":
        sc.pp.log1p(adata)
        print("Applied log1p to linear-scale values.")
    else:
        print("Already log-scaled; no transformation applied.")
    return scale
