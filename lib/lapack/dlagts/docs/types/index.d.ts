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
* Interface describing `dlagts`.
*/
interface Routine {
	/**
	* Solves the system (T - lambda_I)_x = y or (T - lambda_I)__T_x = y using.
	*
	* @param job - `job`
	* @param N - number of columns
	* @param a - `a`
	* @param strideA - stride of `A`
	* @param b - `b`
	* @param strideB - stride of `B`
	* @param c - `c`
	* @param strideC - stride of `C`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param IN - `IN`
	* @param strideIN - stride of `IN`
	* @param y - `y`
	* @param strideY - stride of `Y`
	* @param tol - `tol`
	* @returns result
	*/
	( job: string, N: number, a: Float64Array, strideA: number, b: Float64Array, strideB: number, c: Float64Array, strideC: number, d: Float64Array, strideD: number, IN: Float64Array, strideIN: number, y: Float64Array, strideY: number, tol: number ): Float64Array;

	/**
	* Solves the system (T - lambda_I)_x = y or (T - lambda_I)__T_x = y using using alternative indexing semantics.
	*
	* @param job - `job`
	* @param N - number of columns
	* @param a - `a`
	* @param strideA - stride of `A`
	* @param offsetA - starting index for `A`
	* @param b - `b`
	* @param strideB - stride of `B`
	* @param offsetB - starting index for `B`
	* @param c - `c`
	* @param strideC - stride of `C`
	* @param offsetC - starting index for `C`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param IN - `IN`
	* @param strideIN - stride of `IN`
	* @param offsetIN - starting index for `IN`
	* @param y - `y`
	* @param strideY - stride of `Y`
	* @param offsetY - starting index for `Y`
	* @param tol - `tol`
	* @returns result
	*/
	strided( job: string, N: number, a: Float64Array, strideA: number, offsetA: number, b: Float64Array, strideB: number, offsetB: number, c: Float64Array, strideC: number, offsetC: number, d: Float64Array, strideD: number, offsetD: number, IN: Float64Array, strideIN: number, offsetIN: number, y: Float64Array, strideY: number, offsetY: number, tol: number ): Float64Array;
}

/**
* Solves the system (T - lambda_I)_x = y or (T - lambda_I)__T_x = y using.
*/
declare var dlagts: Routine;


// EXPORTS //

export = dlagts;
