/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/**
* Interface describing `drotg`.
*/
interface Routine {
	/**
	* Constructs a Givens plane rotation.
	*
	* @param ab - `ab`
	* @param strideAB - stride of `AB`
	* @param cs - `cs`
	* @param strideCS - stride of `CS`
	* @returns result
	*/
	( ab: Float64Array, strideAB: number, cs: Float64Array, strideCS: number ): void;

	/**
	* Constructs a Givens plane rotation using alternative indexing semantics.
	*
	* @param ab - `ab`
	* @param strideAB - stride of `AB`
	* @param offsetAB - starting index for `AB`
	* @param cs - `cs`
	* @param strideCS - stride of `CS`
	* @param offsetCS - starting index for `CS`
	* @returns result
	*/
	strided( ab: Float64Array, strideAB: number, offsetAB: number, cs: Float64Array, strideCS: number, offsetCS: number ): void;
}

/**
* Constructs a Givens plane rotation.
*/
declare var drotg: Routine;


// EXPORTS //

export = drotg;
