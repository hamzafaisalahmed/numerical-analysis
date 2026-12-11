import numpy as np











def gauss_seidel(A, b, x0=None, tol=1e-8, max_iter=1000):
    """
    Solve Ax = b iteratively (B&F Algorithm 7.2).
    Stop when ||x(k) - x(k-1)||_inf / ||x(k)||_inf < tol.

    Parameters
    ----------
    A : array_like
        Square coefficient matrix of shape (n, n).
    b : array_like
        Right-hand side vector of shape (n,).
    x0 : array_like or None, optional
        Initial guess vector of shape (n,). Defaults to zeros.
    tol : float, optional
        Relative stopping tolerance. Defaults to 1e-8.
    max_iter : int, optional
        Maximum iterations. Defaults to 1000.

    Returns
    -------
    dict with keys:
      "x"          -- the final iterate
      "iterations" -- number of iterations performed
      "converged"  -- True / False
      "history"    -- list of all iterates (for error plots)

    Raises
    ------
    ValueError -- A not square, size mismatch, or a zero on the
                  diagonal (report WHICH row)

    Examples
    --------
    >>> gauss_seidel([[4, -1], [-1, 4]], [3, 3])["converged"]
    True
    """
    A = np.asarray(A, dtype=float)
    b = np.asarray(b, dtype=float)

    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("A is not square")
    n = A.shape[0]

    if b.ndim != 1 or b.shape[0] != n:
        raise ValueError("size mismatch between A and b")

    if x0 is None:
        x = np.zeros(n, dtype=float)
    else:
        x = np.asarray(x0, dtype=float).copy()
        if x.ndim != 1 or x.shape[0] != n:
            raise ValueError("size missmatch between A and x0")

    for i in range(n):
        if A[i, i] == 0:
            raise ValueError(f"zero on the diagonal at row {i}.")

    history = [x.copy()]
    converged = False
    iterations = 0

    for k in range(1, max_iter + 1):
        x_prev = x.copy()
        for i in range(n):
            total = 0.0
            for j in range(n):
                if j < i:
                    total += A[i, j] * x[j]
                elif j > i:
                    total += A[i, j] * x_prev[j]
            x[i] = (b[i] - total) / A[i, i]

        iterations = k
        history.append(x.copy())

        diff = np.max(np.abs(x - x_prev))
        norm_x = np.max(np.abs(x))
        if (norm_x == 0 and diff == 0) or (norm_x > 0 and diff / norm_x < tol):
            converged = True
            break

    return {"x": x, "iterations": iterations, "converged": converged, "history": history}



def is_strictly_diagonally_dominant(A):
    """
    Return True if |a_ii| > sum_{j != i} |a_ij| for every row i.

    Parameters
    ----------
    A : array_like
        Square matrix of shape (n, n).

    Returns
    -------
    bool
        True if A is strictly diagonally dominant, False otherwise.

    Raises
    ------
    None

    Examples
    --------
    >>> is_strictly_diagonally_dominant([[4, -1], [1, 3]])
    True
    """
    A = np.asarray(A, dtype=float)
    diagonal = np.abs(np.diag(A))
    off_diag = np.sum(np.abs(A), axis=1) - diagonal
    return bool(np.all(diagonal > off_diag))


