"""Strict readers for the three canonical h0 sparse matrix encodings."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix


class MatrixSchemaError(ValueError):
    """An h0 matrix is missing fields or violates its frozen sparse schema."""


def _require(mapping: dict[str, Any], key: str, where: str) -> Any:
    if key not in mapping:
        raise MatrixSchemaError(f"missing {where}.{key}")
    return mapping[key]


def _number(value: Any, where: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise MatrixSchemaError(f"{where} must be numeric")
    result = float(value)
    if not math.isfinite(result):
        raise MatrixSchemaError(f"{where} must be finite")
    return result


def csr_from_scipy(record: dict[str, Any], scalar_dofs: int) -> csr_matrix:
    raw = _require(record, "matrix", "scipy")
    if not isinstance(raw, dict) or raw.get("format") != "csr_zero_based":
        raise MatrixSchemaError("scipy.matrix must use csr_zero_based format")
    n = 3 * scalar_dofs
    if raw.get("row_count") != n or raw.get("column_count") != n:
        raise MatrixSchemaError("scipy.matrix dimensions do not match frozen vector DOFs")
    indptr = np.asarray(_require(raw, "indptr", "scipy.matrix"), dtype=np.int64)
    indices = np.asarray(_require(raw, "indices", "scipy.matrix"), dtype=np.int64)
    values = np.asarray([_number(x, "scipy.matrix.values") for x in _require(raw, "values", "scipy.matrix")], dtype=float)
    if indptr.shape != (n + 1,) or indptr[0] != 0 or indptr[-1] != len(indices) or len(indices) != len(values):
        raise MatrixSchemaError("scipy.matrix CSR pointer/data lengths are inconsistent")
    if raw.get("nnz") != len(values):
        raise MatrixSchemaError("scipy.matrix nnz field disagrees with values")
    if np.any(np.diff(indptr) < 0) or np.any(indices < 0) or np.any(indices >= n):
        raise MatrixSchemaError("scipy.matrix CSR indices are invalid")
    matrix = csr_matrix((values, indices, indptr), shape=(n, n))
    for row in range(n):
        if len(set(indices[indptr[row]:indptr[row + 1]].tolist())) != indptr[row + 1] - indptr[row]:
            raise MatrixSchemaError("scipy.matrix CSR row contains duplicate column indices")
    return matrix


def csr_from_rust_assembly(record: dict[str, Any], scalar_dofs: int, patch_count: int) -> csr_matrix:
    if record.get("stiffness_format") != "block_csr_3x3":
        raise MatrixSchemaError("rust assembly stiffness_format must be block_csr_3x3")
    if record.get("stiffness_block_size") != 3 or record.get("stiffness_index_semantics") != "scalar_dof_block":
        raise MatrixSchemaError("rust assembly block CSR semantics are unsupported")
    if record.get("stiffness_index_base") != 0 or record.get("stiffness_block_value_order") != "row_major":
        raise MatrixSchemaError("rust assembly CSR index base or block value order is unsupported")
    if record.get("vector_dof_count") != 3 * scalar_dofs or record.get("patch_count") != patch_count:
        raise MatrixSchemaError("rust assembly dimensions or patch count differ from the frozen h0 manifest")
    offsets = np.asarray(_require(record, "matrix_offsets", "rust_assembly"), dtype=np.int64)
    columns = np.asarray(_require(record, "matrix_columns", "rust_assembly"), dtype=np.int64)
    blocks = _require(record, "matrix_block_values_row_major", "rust_assembly")
    if offsets.shape != (scalar_dofs + 1,) or offsets[0] != 0 or offsets[-1] != len(columns):
        raise MatrixSchemaError("rust assembly block CSR offsets are inconsistent")
    if np.any(np.diff(offsets) < 0) or np.any(columns < 0) or np.any(columns >= scalar_dofs):
        raise MatrixSchemaError("rust assembly block CSR indices are invalid")
    for row in range(scalar_dofs):
        row_columns = columns[offsets[row]:offsets[row + 1]].tolist()
        if len(set(row_columns)) != len(row_columns):
            raise MatrixSchemaError("rust assembly block CSR row has duplicate columns")
    if not isinstance(blocks, list) or len(blocks) != len(columns):
        raise MatrixSchemaError("rust assembly block-value count does not match columns")
    rows: list[int] = []
    cols: list[int] = []
    values: list[float] = []
    for scalar_row in range(scalar_dofs):
        for entry in range(int(offsets[scalar_row]), int(offsets[scalar_row + 1])):
            scalar_col = int(columns[entry])
            block = blocks[entry]
            if not isinstance(block, list) or len(block) != 9:
                raise MatrixSchemaError(f"rust assembly block {entry} must contain nine row-major values")
            for comp_row in range(3):
                for comp_col in range(3):
                    rows.append(3 * scalar_row + comp_row)
                    cols.append(3 * scalar_col + comp_col)
                    values.append(_number(block[3 * comp_row + comp_col], f"rust_assembly block {entry}"))
    n = 3 * scalar_dofs
    matrix = coo_matrix((values, (rows, cols)), shape=(n, n)).tocsr()
    matrix.sum_duplicates()
    return matrix


def csr_from_gismo(record: dict[str, Any], scalar_dofs: int) -> csr_matrix:
    raw = _require(record, "canonical_full_stiffness", "gismo")
    if not isinstance(raw, dict) or raw.get("index_space") != "Rust canonical interleaved vector DOFs":
        raise MatrixSchemaError("gismo stiffness is not in Rust canonical interleaved vector ID space")
    n = 3 * scalar_dofs
    if raw.get("shape") != [n, n] or raw.get("storage") != "coordinate triples [row,column,value]":
        raise MatrixSchemaError("gismo canonical stiffness format/dimensions are unsupported")
    entries = raw.get("entries")
    if not isinstance(entries, list):
        raise MatrixSchemaError("gismo stiffness entries must be an array")
    rows, cols, values = [], [], []
    seen: set[tuple[int, int]] = set()
    for i, item in enumerate(entries):
        if not isinstance(item, list) or len(item) != 3:
            raise MatrixSchemaError(f"gismo stiffness entry {i} must be [row,column,value]")
        row, col = item[0], item[1]
        if isinstance(row, bool) or not isinstance(row, int) or isinstance(col, bool) or not isinstance(col, int):
            raise MatrixSchemaError(f"gismo stiffness entry {i} indices must be integers")
        if not (0 <= row < n and 0 <= col < n):
            raise MatrixSchemaError(f"gismo stiffness entry {i} index is out of range")
        if (row, col) in seen:
            raise MatrixSchemaError("gismo canonical COO matrix contains duplicate entries")
        seen.add((row, col))
        rows.append(row)
        cols.append(col)
        values.append(_number(item[2], f"gismo stiffness entry {i}"))
    if raw.get("nonzeros") != len(values):
        raise MatrixSchemaError("gismo stiffness nonzeros field disagrees with entries")
    matrix = coo_matrix((values, (rows, cols)), shape=(n, n)).tocsr()
    matrix.sort_indices()
    return matrix
