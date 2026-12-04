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
* Interface describing `zlangt`.
*/
interface Routine {
	/**
	* Returns the norm of a complex general tridiagonal matrix A.
	*
	* @param norm - `norm`
	* @param N - number of columns
	* @param DL - `DL`
	* @param strideDL - stride of `DL`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param DU - `DU`
	* @param strideDU - stride of `DU`
	* @returns result
	*/
	( norm: string, N: number, DL: Float64Array, strideDL: number, d: Float64Array, strideD: number, DU: Float64Array, strideDU: number ): Float64Array;

	/**
	* Returns the norm of a complex general tridiagonal matrix A using alternative indexing semantics.
	*
	* @param norm - `norm`
	* @param N - number of columns
	* @param DL - `DL`
	* @param strideDL - stride of `DL`
	* @param offsetDL - starting index for `DL`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param DU - `DU`
	* @param strideDU - stride of `DU`
	* @param offsetDU - starting index for `DU`
	* @returns result
	*/
	strided( norm: string, N: number, DL: Float64Array, strideDL: number, offsetDL: number, d: Float64Array, strideD: number, offsetD: number, DU: Float64Array, strideDU: number, offsetDU: number ): Float64Array;
}

/**
* Returns the norm of a complex general tridiagonal matrix A.
*/
declare var zlangt: Routine;


// EXPORTS //

export = zlangt;
