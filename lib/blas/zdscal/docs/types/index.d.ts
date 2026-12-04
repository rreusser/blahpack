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
* Interface describing `zdscal`.
*/
interface Routine {
	/**
	* Scale a complex double-precision vector by a double-precision constant.
	*
	* @param N - number of columns
	* @param da - `da`
	* @param zx - `zx`
	* @param strideX - stride of `X`
	* @returns result
	*/
	( N: number, da: number, zx: number, strideX: number ): Float64Array;

	/**
	* Scale a complex double-precision vector by a double-precision constant using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param da - `da`
	* @param zx - `zx`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @returns result
	*/
	strided( N: number, da: number, zx: number, strideX: number, offsetX: number ): Float64Array;
}

/**
* Scale a complex double-precision vector by a double-precision constant.
*/
declare var zdscal: Routine;


// EXPORTS //

export = zdscal;
