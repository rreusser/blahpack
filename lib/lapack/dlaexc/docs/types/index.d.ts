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
* Interface describing `dlaexc`.
*/
interface Routine {
	/**
	* Swaps adjacent diagonal blocks T11 and T22 of order 1 or 2 in an upper.
	*
	* @param wantq - `wantq`
	* @param N - number of columns
	* @param T - `T`
	* @param LDT - leading dimension of `T`
	* @param Q - `Q`
	* @param LDQ - leading dimension of `Q`
	* @param j1 - `j1`
	* @param n1 - `n1`
	* @param n2 - `n2`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @returns result
	*/
	( wantq: boolean, N: number, T: Float64Array, LDT: number, Q: Float64Array, LDQ: number, j1: number, n1: number, n2: number, WORK: Float64Array, strideWORK: number ): Float64Array;

	/**
	* Swaps adjacent diagonal blocks T11 and T22 of order 1 or 2 in an upper using alternative indexing semantics.
	*
	* @param wantq - `wantq`
	* @param N - number of columns
	* @param T - `T`
	* @param strideT1 - stride of `T`
	* @param strideT2 - stride of `T`
	* @param offsetT - starting index for `T`
	* @param Q - `Q`
	* @param strideQ1 - stride of `Q`
	* @param strideQ2 - stride of `Q`
	* @param offsetQ - starting index for `Q`
	* @param j1 - `j1`
	* @param n1 - `n1`
	* @param n2 - `n2`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( wantq: boolean, N: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number, Q: Float64Array, strideQ1: number, strideQ2: number, offsetQ: number, j1: number, n1: number, n2: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Swaps adjacent diagonal blocks T11 and T22 of order 1 or 2 in an upper.
*/
declare var dlaexc: Routine;


// EXPORTS //

export = dlaexc;
