/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from ARPACK (arpack-ng 3.9.1), Copyright (c) 1996-2008 Rice
* University. Developed by D.C. Sorensen, R.B. Lehoucq, C. Yang, and
* K. Maschhoff, under the BSD-3-Clause license. See LICENSE.txt in the
* repository root for the full license text and upstream attribution.
*/

// TypeScript Version: 4.1

/// <reference types="@stdlib/types"/>

/**
* Persistent reverse-communication state for `dgetv0`. Pass `{}` on the first
* call and thread the same object through every subsequent call.
*/
type State = Record<string, unknown>;

/**
* Interface describing `dgetv0`.
*/
interface Routine {
	/**
	* Generates the initial residual vector for the symmetric Lanczos/Arnoldi iteration, orthogonal to the current `V` basis, via reverse communication.
	*
	* @param state - persistent reverse-communication state (pass `{}` on first use)
	* @param ido - reverse-communication flag (length-1; in/out)
	* @param bmat - `'I'` (standard) or `'G'` (generalized) eigenproblem
	* @param itry - restart attempt counter (>= 1)
	* @param initv - if `true`, `resid` already holds an initial vector; if `false`, it is randomized
	* @param N - order of the problem
	* @param j - 0-based column of `V` the residual vector extends (orthogonalized against columns `0..j-1`; `j > 0` is a restart)
	* @param V - Lanczos/Arnoldi basis (N-by-(j+1), column-major)
	* @param ldv - leading dimension of `V`
	* @param resid - residual vector (length N; in/out)
	* @param rnorm - B-norm of the generated residual (length-1; out)
	* @param ipntr - pointers into `workd` for the operator (0-based; out)
	* @param workd - reverse-communication workspace (length >= 2*N)
	* @returns IERR (0 on success, -1 if refinement failed)
	*/
	( state: State, ido: Int32Array, bmat: string, itry: number, initv: boolean, N: number, j: number, V: Float64Array, ldv: number, resid: Float64Array, rnorm: Float64Array, ipntr: Int32Array, workd: Float64Array ): number;

	/**
	* Generates the initial residual vector for the symmetric Lanczos/Arnoldi iteration, orthogonal to the current `V` basis, via reverse communication, using alternative indexing semantics.
	*
	* @param state - persistent reverse-communication state (pass `{}` on first use)
	* @param ido - reverse-communication flag (length-1; in/out)
	* @param bmat - `'I'` (standard) or `'G'` (generalized) eigenproblem
	* @param itry - restart attempt counter (>= 1)
	* @param initv - if `true`, `resid` already holds an initial vector; if `false`, it is randomized
	* @param N - order of the problem
	* @param j - 0-based column of `V` the residual vector extends (orthogonalized against columns `0..j-1`; `j > 0` is a restart)
	* @param V - Lanczos/Arnoldi basis (N-by-(j+1))
	* @param strideV1 - stride of the first (row) dimension of `V`
	* @param strideV2 - stride of the second (column) dimension of `V`
	* @param offsetV - starting index for `V`
	* @param resid - residual vector (length N; in/out)
	* @param strideResid - stride length for `resid`
	* @param offsetResid - starting index for `resid`
	* @param rnorm - B-norm of the generated residual (length-1; out)
	* @param ipntr - pointers into `workd` for the operator (0-based; out)
	* @param strideIpntr - stride length for `ipntr`
	* @param offsetIpntr - starting index for `ipntr`
	* @param workd - reverse-communication workspace (length >= 2*N)
	* @param strideWorkd - stride length for `workd`
	* @param offsetWorkd - starting index for `workd`
	* @returns IERR (0 on success, -1 if refinement failed)
	*/
	strided( state: State, ido: Int32Array, bmat: string, itry: number, initv: boolean, N: number, j: number, V: Float64Array, strideV1: number, strideV2: number, offsetV: number, resid: Float64Array, strideResid: number, offsetResid: number, rnorm: Float64Array, ipntr: Int32Array, strideIpntr: number, offsetIpntr: number, workd: Float64Array, strideWorkd: number, offsetWorkd: number ): number;
}

/**
* Generates the initial residual vector for the symmetric Lanczos/Arnoldi iteration via reverse communication.
*/
declare var dgetv0: Routine;


// EXPORTS //

export = dgetv0;
