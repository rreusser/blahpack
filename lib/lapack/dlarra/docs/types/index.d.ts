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
* Interface describing `dlarra`.
*/
interface Routine {
	/**
	* Computes the splitting points with threshold based on the representation.
	*
	* @param N - number of columns
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param e - `e`
	* @param strideE - stride of `E`
	* @param E2 - `E2`
	* @param strideE2 - stride of `E`
	* @param spltol - `spltol`
	* @param tnrm - `tnrm`
	* @param nsplit - `nsplit`
	* @param ISPLIT - `ISPLIT`
	* @param strideISPLIT - stride of `ISPLIT`
	* @returns result
	*/
	( N: number, d: Float64Array, strideD: number, e: Float64Array, strideE: number, E2: number, strideE2: number, spltol: number, tnrm: number, nsplit: number, ISPLIT: Int32Array, strideISPLIT: number ): Float64Array;

	/**
	* Computes the splitting points with threshold based on the representation using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param e - `e`
	* @param strideE - stride of `E`
	* @param offsetE - starting index for `E`
	* @param E2 - `E2`
	* @param strideE2 - stride of `E`
	* @param offsetE2 - starting index for `E2`
	* @param spltol - `spltol`
	* @param tnrm - `tnrm`
	* @param nsplit - `nsplit`
	* @param ISPLIT - `ISPLIT`
	* @param strideISPLIT - stride of `ISPLIT`
	* @param offsetISPLIT - starting index for `ISPLIT`
	* @returns result
	*/
	strided( N: number, d: Float64Array, strideD: number, offsetD: number, e: Float64Array, strideE: number, offsetE: number, E2: number, strideE2: number, offsetE2: number, spltol: number, tnrm: number, nsplit: number, ISPLIT: Int32Array, strideISPLIT: number, offsetISPLIT: number ): Float64Array;
}

/**
* Computes the splitting points with threshold based on the representation.
*/
declare var dlarra: Routine;


// EXPORTS //

export = dlarra;
