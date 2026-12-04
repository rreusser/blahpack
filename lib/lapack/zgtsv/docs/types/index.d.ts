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
* Interface describing `zgtsv`.
*/
interface Routine {
	/**
	* Solves a complex general tridiagonal system of linear equations A * X = B.
	*
	* @param N - number of columns
	* @param nrhs - number of right-hand sides
	* @param DL - `DL`
	* @param strideDL - stride of `DL`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param DU - `DU`
	* @param strideDU - stride of `DU`
	* @param B - `B`
	* @param LDB - leading dimension of `B`
	* @returns result
	*/
	( N: number, nrhs: number, DL: Float64Array, strideDL: number, d: Float64Array, strideD: number, DU: Float64Array, strideDU: number, B: Float64Array, LDB: number ): Float64Array;

	/**
	* Solves a complex general tridiagonal system of linear equations A * X = B using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param nrhs - number of right-hand sides
	* @param DL - `DL`
	* @param strideDL - stride of `DL`
	* @param offsetDL - starting index for `DL`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param DU - `DU`
	* @param strideDU - stride of `DU`
	* @param offsetDU - starting index for `DU`
	* @param B - `B`
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @returns result
	*/
	strided( N: number, nrhs: number, DL: Float64Array, strideDL: number, offsetDL: number, d: Float64Array, strideD: number, offsetD: number, DU: Float64Array, strideDU: number, offsetDU: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number ): Float64Array;
}

/**
* Solves a complex general tridiagonal system of linear equations A * X = B.
*/
declare var zgtsv: Routine;


// EXPORTS //

export = zgtsv;
