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
* Interface describing `zlaqge`.
*/
interface Routine {
	/**
	* Equilibrates a complex general M-by-N matrix A using the row and column.
	*
	* @param M - number of rows
	* @param N - number of columns
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param r - `r`
	* @param strideR - stride of `R`
	* @param c - `c`
	* @param strideC - stride of `C`
	* @param rowcnd - `rowcnd`
	* @param colcnd - `colcnd`
	* @param amax - `amax`
	* @returns result
	*/
	( M: number, N: number, A: Float64Array, LDA: number, r: Float64Array, strideR: number, c: Float64Array, strideC: number, rowcnd: number, colcnd: number, amax: number ): Float64Array;

	/**
	* Equilibrates a complex general M-by-N matrix A using the row and column using alternative indexing semantics.
	*
	* @param M - number of rows
	* @param N - number of columns
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param r - `r`
	* @param strideR - stride of `R`
	* @param offsetR - starting index for `R`
	* @param c - `c`
	* @param strideC - stride of `C`
	* @param offsetC - starting index for `C`
	* @param rowcnd - `rowcnd`
	* @param colcnd - `colcnd`
	* @param amax - `amax`
	* @param equed - `equed`
	* @returns result
	*/
	strided( M: number, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, r: Float64Array, strideR: number, offsetR: number, c: Float64Array, strideC: number, offsetC: number, rowcnd: number, colcnd: number, amax: number, equed: string ): Float64Array;
}

/**
* Equilibrates a complex general M-by-N matrix A using the row and column.
*/
declare var zlaqge: Routine;


// EXPORTS //

export = zlaqge;
