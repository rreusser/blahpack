/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/**
* Interface describing `dznrm2`.
*/
interface Routine {
	/**
	* Computes the Euclidean norm of a complex double-precision floating-point vector.
	*
	* @param N - number of columns
	* @param zx - `zx`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @returns result
	*/
	( N: number, zx: number, strideX: number, offsetX: number ): Float64Array;
}

/**
* Computes the Euclidean norm of a complex double-precision floating-point vector.
*/
declare var dznrm2: Routine;


// EXPORTS //

export = dznrm2;
