"""Sparse feature-by-sample count tables."""

import pandas as pd
from scipy.sparse import csr_matrix


class CountTable:
    """A CSR count matrix with aligned per-feature metadata and sample IDs.

    Rows are features, columns are samples. ``to_pandas()`` materializes
    the full table or a subset defined by a filter annotation.
    """

    def __init__(self, matrix, features, sample_ids):
        self.matrix = csr_matrix(matrix)
        self.features = features.reset_index(drop=True).copy()
        self.index = features.index.copy()
        self.sample_ids = list(sample_ids)
        if self.matrix.shape != (len(self.features), len(self.sample_ids)):
            raise ValueError("matrix shape must match features and sample_ids")
        if self.features.columns.intersection(self.sample_ids).size:
            raise ValueError("feature columns and sample IDs must not overlap")
        self.attrs = {}

    def __len__(self):
        return self.matrix.shape[0]

    def __contains__(self, column):
        return column in self.columns

    @property
    def shape(self):
        return self.matrix.shape

    @property
    def columns(self):
        return self.features.columns.append(pd.Index(self.sample_ids))

    def __getitem__(self, column):
        if column in self.features:
            return self.features[column].set_axis(self.index)
        if column in self.sample_ids:
            return pd.Series(self.matrix[:, self.sample_ids.index(column)].toarray().ravel(), index=self.index)
        raise KeyError(column)

    def copy(self):
        result = CountTable(self.matrix.copy(), self.features, self.sample_ids)
        result.index = self.index.copy()
        result.attrs = self.attrs.copy()
        return result

    def to_pandas(self, state="full", force_show=False):
        """Return a dense DataFrame for the selected filter state.

        Use ``state="prefiltered"`` or ``state="postfiltered"`` to keep only
        features that passed the corresponding filter. A missing filter
        annotation or a selected matrix with at least one billion cells
        prints an explanation and returns None. Use ``force_show=True`` to
        override the size limit.
        """
        filter_columns = {
            "full": None,
            "prefiltered": "prefilter_pass",
            "postfiltered": "postfilter_pass",
        }
        if state not in filter_columns:
            raise ValueError("state must be 'full', 'prefiltered', or 'postfiltered'")

        features = self.features
        row_mask = slice(None)
        filter_column = filter_columns[state]
        if filter_column is not None:
            if filter_column not in features:
                print(
                    f"The {state!r} state is unavailable because the feature "
                    f"column {filter_column!r} does not exist. Apply the "
                    "corresponding filter first or use state='full'."
                )
                return None
            row_mask = features[filter_column].eq(True).to_numpy(dtype=bool, na_value=False)
            features = features.loc[row_mask]

        n_features, n_samples = len(features), self.matrix.shape[1]
        n_cells = n_features * n_samples
        if n_cells >= 1_000_000_000 and not force_show:
            dense_gib = n_cells * self.matrix.dtype.itemsize / 1024**3
            print(
                f"CountTable.to_pandas() skipped the {state!r} matrix with "
                f"{n_features:,} features × {n_samples:,} samples "
                f"({n_cells:,} cells). The limit is fewer than 1,000,000,000 "
                f"cells. The dense count array alone would use about "
                f"{dense_gib:.1f} GiB. Select a filtered state if available "
                "or pass force_show=True if you have enough memory."
            )
            return None

        matrix = self.matrix if filter_column is None else self.matrix[row_mask]
        counts = pd.DataFrame(matrix.toarray(), columns=self.sample_ids)
        result = pd.concat([features.reset_index(drop=True), counts], axis=1)
        result.index = self.index[row_mask].copy()
        result.attrs = self.attrs.copy()
        return result

    def __call__(self, chain=None):
        if not hasattr(self, "_analyzer"):
            raise TypeError("Only Analyzer results support chain selection")
        return self._analyzer._get_result(self._result_name, chain=chain)
