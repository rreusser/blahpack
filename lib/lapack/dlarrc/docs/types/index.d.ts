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
* Interface describing `dlarrc`.
*/
interface Routine {
	/**
	* Counts the number of eigenvalues of a symmetric tridiagonal matrix in an interval.
	*
	* @param jobt - `jobt`
	* @param N - number of columns
	* @param vl - `vl`
	* @param vu - `vu`
	* @param D - `D`
	* @param E - `E`
	* @param pivmin - `pivmin`
	* @returns result
	*/
	( jobt: string, N: number, vl: number, vu: number, D: Float64Array, E: Float64Array, pivmin: number ): Float64Array;

	/**
	* Counts the number of eigenvalues of a symmetric tridiagonal matrix in an interval using alternative indexing semantics.
	*
	* @param jobt - `jobt`
	* @param N - number of columns
	* @param vl - `vl`
	* @param vu - `vu`
	* @param D - `D`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param E - `E`
	* @param strideE - stride of `E`
	* @param offsetE - starting index for `E`
	* @param pivmin - `pivmin`
	* @returns result
	*/
	strided( jobt: string, N: number, vl: number, vu: number, D: Float64Array, strideD: number, offsetD: number, E: Float64Array, strideE: number, offsetE: number, pivmin: number ): Float64Array;
}

/**
* Counts the number of eigenvalues of a symmetric tridiagonal matrix in an interval.
*/
declare var dlarrc: Routine;


// EXPORTS //

export = dlarrc;
