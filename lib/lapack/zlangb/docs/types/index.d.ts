/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/**
* Interface describing `zlangb`.
*/
interface Routine {
	/**
	* Returns the norm of a complex general band matrix.
	*
	* @param norm - `norm`
	* @param N - number of columns
	* @param KL - `KL`
	* @param KU - `KU`
	* @param AB - `AB`
	* @param LDAB - leading dimension of `AB`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @returns result
	*/
	( norm: string, N: number, KL: number, KU: number, AB: Float64Array, LDAB: number, WORK: Float64Array, strideWORK: number ): Float64Array;

	/**
	* Returns the norm of a complex general band matrix using alternative indexing semantics.
	*
	* @param norm - `norm`
	* @param N - number of columns
	* @param KL - `KL`
	* @param KU - `KU`
	* @param AB - `AB`
	* @param strideAB1 - stride of `AB`
	* @param strideAB2 - stride of `AB`
	* @param offsetAB - starting index for `AB`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( norm: string, N: number, KL: number, KU: number, AB: Float64Array, strideAB1: number, strideAB2: number, offsetAB: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Returns the norm of a complex general band matrix.
*/
declare var zlangb: Routine;


// EXPORTS //

export = zlangb;
