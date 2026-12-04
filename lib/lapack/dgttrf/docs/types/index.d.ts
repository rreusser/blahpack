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
* Interface describing `dgttrf`.
*/
interface Routine {
	/**
	* Computes an LU factorization of a real tridiagonal matrix A using.
	*
	* @param N - number of columns
	* @param DL - `DL`
	* @param strideDL - stride of `DL`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param DU - `DU`
	* @param strideDU - stride of `DU`
	* @param DU2 - `DU2`
	* @param strideDU2 - stride of `DU`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @returns result
	*/
	( N: number, DL: Float64Array, strideDL: number, d: Float64Array, strideD: number, DU: Float64Array, strideDU: number, DU2: number, strideDU2: number, IPIV: Int32Array, strideIPIV: number ): Float64Array;

	/**
	* Computes an LU factorization of a real tridiagonal matrix A using using alternative indexing semantics.
	*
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
	* @param DU2 - `DU2`
	* @param strideDU2 - stride of `DU`
	* @param offsetDU2 - starting index for `DU2`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @returns result
	*/
	strided( N: number, DL: Float64Array, strideDL: number, offsetDL: number, d: Float64Array, strideD: number, offsetD: number, DU: Float64Array, strideDU: number, offsetDU: number, DU2: number, strideDU2: number, offsetDU2: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number ): Float64Array;
}

/**
* Computes an LU factorization of a real tridiagonal matrix A using.
*/
declare var dgttrf: Routine;


// EXPORTS //

export = dgttrf;
