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
* Interface describing `dlasq5`.
*/
interface Routine {
	/**
	* Computes one dqds transform in ping-pong form with a shift.
	*
	* @param i0 - `i0`
	* @param n0 - `n0`
	* @param z - `z`
	* @param stride - stride of ``
	* @param pp - `pp`
	* @param tau - in/out shift (length-1 array)
	* @param sigma - `sigma`
	* @param ieee - `ieee`
	* @param eps - `eps`
	* @returns result
	*/
	( i0: number, n0: number, z: number, stride: number, pp: number, tau: Float64Array, sigma: number, ieee: number, eps: number ): Float64Array;

	/**
	* Computes one dqds transform in ping-pong form with a shift using alternative indexing semantics.
	*
	* @param i0 - `i0`
	* @param n0 - `n0`
	* @param z - `z`
	* @param stride - stride of ``
	* @param offset - starting index for ``
	* @param pp - `pp`
	* @param tau - in/out shift (length-1 array)
	* @param sigma - `sigma`
	* @param ieee - `ieee`
	* @param eps - `eps`
	* @returns result
	*/
	strided( i0: number, n0: number, z: number, stride: number, offset: number, pp: number, tau: Float64Array, sigma: number, ieee: number, eps: number ): Float64Array;
}

/**
* Computes one dqds transform in ping-pong form with a shift.
*/
declare var dlasq5: Routine;


// EXPORTS //

export = dlasq5;
