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
* Interface describing `ztrexc`.
*/
interface Routine {
	/**
	* Reorders the Schur factorization of a complex matrix A = Q*T*Q^H, so that.
	*
	* @param compq - `compq`
	* @param N - number of columns
	* @param T - `T`
	* @param LDT - leading dimension of `T`
	* @param Q - `Q`
	* @param LDQ - leading dimension of `Q`
	* @param ifst - `ifst`
	* @param ilst - `ilst`
	* @returns result
	*/
	( compq: string, N: number, T: Float64Array, LDT: number, Q: Float64Array, LDQ: number, ifst: number, ilst: number ): Float64Array;

	/**
	* Reorders the Schur factorization of a complex matrix A = Q*T*Q^H, so that using alternative indexing semantics.
	*
	* @param compq - `compq`
	* @param N - number of columns
	* @param T - `T`
	* @param strideT1 - stride of `T`
	* @param strideT2 - stride of `T`
	* @param offsetT - starting index for `T`
	* @param Q - `Q`
	* @param strideQ1 - stride of `Q`
	* @param strideQ2 - stride of `Q`
	* @param offsetQ - starting index for `Q`
	* @param ifst - `ifst`
	* @param ilst - `ilst`
	* @returns result
	*/
	strided( compq: string, N: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number, Q: Float64Array, strideQ1: number, strideQ2: number, offsetQ: number, ifst: number, ilst: number ): Float64Array;
}

/**
* Reorders the Schur factorization of a complex matrix A = Q*T*Q^H, so that.
*/
declare var ztrexc: Routine;


// EXPORTS //

export = ztrexc;
