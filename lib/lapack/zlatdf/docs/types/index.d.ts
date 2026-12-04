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
* Interface describing `zlatdf`.
*/
interface Routine {
	/**
	* Computes a contribution to the reciprocal Dif-estimate using the LU factorization computed by zgetc2.
	*
	* @param ijob - `ijob`
	* @param N - number of columns
	* @param Z - `Z`
	* @param LDZ - leading dimension of `Z`
	* @param RHS - `RHS`
	* @param strideRHS - stride of `RHS`
	* @param rdsum - `rdsum`
	* @param rdscal - `rdscal`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param JPIV - `JPIV`
	* @param strideJPIV - stride of `JPIV`
	* @returns result
	*/
	( ijob: number, N: number, Z: Float64Array, LDZ: number, RHS: Float64Array, strideRHS: number, rdsum: number, rdscal: number, IPIV: Int32Array, strideIPIV: number, JPIV: Int32Array, strideJPIV: number ): Float64Array;

	/**
	* Computes a contribution to the reciprocal Dif-estimate using the LU factorization computed by zgetc2 using alternative indexing semantics.
	*
	* @param ijob - `ijob`
	* @param N - number of columns
	* @param Z - `Z`
	* @param strideZ1 - stride of `Z`
	* @param strideZ2 - stride of `Z`
	* @param offsetZ - starting index for `Z`
	* @param RHS - `RHS`
	* @param strideRHS - stride of `RHS`
	* @param offsetRHS - starting index for `RHS`
	* @param rdsum - `rdsum`
	* @param rdscal - `rdscal`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param JPIV - `JPIV`
	* @param strideJPIV - stride of `JPIV`
	* @param offsetJPIV - starting index for `JPIV`
	* @returns result
	*/
	strided( ijob: number, N: number, Z: Float64Array, strideZ1: number, strideZ2: number, offsetZ: number, RHS: Float64Array, strideRHS: number, offsetRHS: number, rdsum: number, rdscal: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, JPIV: Int32Array, strideJPIV: number, offsetJPIV: number ): Float64Array;
}

/**
* Computes a contribution to the reciprocal Dif-estimate using the LU factorization computed by zgetc2.
*/
declare var zlatdf: Routine;


// EXPORTS //

export = zlatdf;
