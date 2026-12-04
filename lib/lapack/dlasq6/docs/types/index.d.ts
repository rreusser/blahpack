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
* Interface describing `dlasq6`.
*/
interface Routine {
	/**
	* Computes one dqds transform in ping-pong form without a shift.
	*
	* @param i0 - `i0`
	* @param n0 - `n0`
	* @param z - `z`
	* @param stride - stride of ``
	* @param pp - `pp`
	* @returns result
	*/
	( i0: number, n0: number, z: number, stride: number, pp: number ): Float64Array;

	/**
	* Computes one dqds transform in ping-pong form without a shift using alternative indexing semantics.
	*
	* @param i0 - `i0`
	* @param n0 - `n0`
	* @param z - `z`
	* @param stride - stride of ``
	* @param offset - starting index for ``
	* @param pp - `pp`
	* @returns result
	*/
	strided( i0: number, n0: number, z: number, stride: number, offset: number, pp: number ): Float64Array;
}

/**
* Computes one dqds transform in ping-pong form without a shift.
*/
declare var dlasq6: Routine;


// EXPORTS //

export = dlasq6;
