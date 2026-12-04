/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/**
* Interface describing `dlagtf`.
*/
interface Routine {
	/**
	* Computes an LU factorization of the matrix (T - lambda_I), where T is an.
	*
	* @param N - number of columns
	* @param a - `a`
	* @param strideA - stride of `A`
	* @param lambda - `lambda`
	* @param b - `b`
	* @param strideB - stride of `B`
	* @param c - `c`
	* @param strideC - stride of `C`
	* @param tol - `tol`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param IN - `IN`
	* @param strideIN - stride of `IN`
	* @returns result
	*/
	( N: number, a: Float64Array, strideA: number, lambda: number, b: Float64Array, strideB: number, c: Float64Array, strideC: number, tol: number, d: Float64Array, strideD: number, IN: Float64Array, strideIN: number ): Float64Array;

	/**
	* Computes an LU factorization of the matrix (T - lambda_I), where T is an using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param a - `a`
	* @param strideA - stride of `A`
	* @param offsetA - starting index for `A`
	* @param lambda - `lambda`
	* @param b - `b`
	* @param strideB - stride of `B`
	* @param offsetB - starting index for `B`
	* @param c - `c`
	* @param strideC - stride of `C`
	* @param offsetC - starting index for `C`
	* @param tol - `tol`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param IN - `IN`
	* @param strideIN - stride of `IN`
	* @param offsetIN - starting index for `IN`
	* @returns result
	*/
	strided( N: number, a: Float64Array, strideA: number, offsetA: number, lambda: number, b: Float64Array, strideB: number, offsetB: number, c: Float64Array, strideC: number, offsetC: number, tol: number, d: Float64Array, strideD: number, offsetD: number, IN: Float64Array, strideIN: number, offsetIN: number ): Float64Array;
}

/**
* Computes an LU factorization of the matrix (T - lambda_I), where T is an.
*/
declare var dlagtf: Routine;


// EXPORTS //

export = dlagtf;
