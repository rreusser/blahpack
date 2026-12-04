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
* Interface describing `dlasdt`.
*/
interface Routine {
	/**
	* Create a tree of subproblems for bidiagonal divide and conquer.
	*
	* @param N - number of columns
	* @param lvl - `lvl`
	* @param nd - `nd`
	* @param INODE - `INODE`
	* @param strideINODE - stride of `INODE`
	* @param NDIML - `NDIML`
	* @param strideNDIML - stride of `NDIML`
	* @param NDIMR - `NDIMR`
	* @param strideNDIMR - stride of `NDIMR`
	* @param msub - `msub`
	* @returns result
	*/
	( N: number, lvl: number, nd: number, INODE: Float64Array, strideINODE: number, NDIML: Float64Array, strideNDIML: number, NDIMR: Float64Array, strideNDIMR: number, msub: number ): void;

	/**
	* Create a tree of subproblems for bidiagonal divide and conquer using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param lvl - `lvl`
	* @param nd - `nd`
	* @param INODE - `INODE`
	* @param strideINODE - stride of `INODE`
	* @param offsetINODE - starting index for `INODE`
	* @param NDIML - `NDIML`
	* @param strideNDIML - stride of `NDIML`
	* @param offsetNDIML - starting index for `NDIML`
	* @param NDIMR - `NDIMR`
	* @param strideNDIMR - stride of `NDIMR`
	* @param offsetNDIMR - starting index for `NDIMR`
	* @param msub - `msub`
	* @returns result
	*/
	strided( N: number, lvl: number, nd: number, INODE: Float64Array, strideINODE: number, offsetINODE: number, NDIML: Float64Array, strideNDIML: number, offsetNDIML: number, NDIMR: Float64Array, strideNDIMR: number, offsetNDIMR: number, msub: number ): void;
}

/**
* Create a tree of subproblems for bidiagonal divide and conquer.
*/
declare var dlasdt: Routine;


// EXPORTS //

export = dlasdt;
