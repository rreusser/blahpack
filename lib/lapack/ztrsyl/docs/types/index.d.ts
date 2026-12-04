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
* Interface describing `ztrsyl`.
*/
interface Routine {
	/**
	* Solves the complex Sylvester matrix equation:.
	*
	* @param trana - `trana`
	* @param tranb - `tranb`
	* @param isgn - `isgn`
	* @param M - number of rows
	* @param N - number of columns
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param B - `B`
	* @param LDB - leading dimension of `B`
	* @param C - `C`
	* @param LDC - leading dimension of `C`
	* @param scale - `scale`
	* @returns result
	*/
	( trana: string, tranb: string, isgn: string, M: number, N: number, A: Float64Array, LDA: number, B: Float64Array, LDB: number, C: Float64Array, LDC: number, scale: number ): Float64Array;

	/**
	* Solves the complex Sylvester matrix equation: using alternative indexing semantics.
	*
	* @param trana - `trana`
	* @param tranb - `tranb`
	* @param isgn - `isgn`
	* @param M - number of rows
	* @param N - number of columns
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param B - `B`
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @param C - `C`
	* @param strideC1 - stride of `C`
	* @param strideC2 - stride of `C`
	* @param offsetC - starting index for `C`
	* @param scale - `scale`
	* @returns result
	*/
	strided( trana: string, tranb: string, isgn: string, M: number, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number, C: Float64Array, strideC1: number, strideC2: number, offsetC: number, scale: number ): Float64Array;
}

/**
* Solves the complex Sylvester matrix equation:.
*/
declare var ztrsyl: Routine;


// EXPORTS //

export = ztrsyl;
