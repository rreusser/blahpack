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
* Interface describing `dlasy2`.
*/
interface Routine {
	/**
	* Solves for the N1-by-N2 matrix X in:.
	*
	* @param ltranl - `ltranl`
	* @param ltranr - `ltranr`
	* @param isgn - `isgn`
	* @param n1 - `n1`
	* @param n2 - `n2`
	* @param TL - `TL`
	* @param LDTL - leading dimension of `TL`
	* @param TR - `TR`
	* @param LDTR - leading dimension of `TR`
	* @param B - `B`
	* @param LDB - leading dimension of `B`
	* @param scale - `scale`
	* @param X - `X`
	* @param LDX - leading dimension of `X`
	* @param xnorm - `xnorm`
	* @returns result
	*/
	( ltranl: boolean, ltranr: boolean, isgn: string, n1: number, n2: number, TL: Float64Array, LDTL: number, TR: Float64Array, LDTR: number, B: Float64Array, LDB: number, scale: number, X: Float64Array, LDX: number, xnorm: number ): Float64Array;

	/**
	* Solves for the N1-by-N2 matrix X in: using alternative indexing semantics.
	*
	* @param ltranl - `ltranl`
	* @param ltranr - `ltranr`
	* @param isgn - `isgn`
	* @param n1 - `n1`
	* @param n2 - `n2`
	* @param TL - `TL`
	* @param strideTL1 - stride of `TL`
	* @param strideTL2 - stride of `TL`
	* @param offsetTL - starting index for `TL`
	* @param TR - `TR`
	* @param strideTR1 - stride of `TR`
	* @param strideTR2 - stride of `TR`
	* @param offsetTR - starting index for `TR`
	* @param B - `B`
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @param scale - `scale`
	* @param X - `X`
	* @param strideX1 - stride of `X`
	* @param strideX2 - stride of `X`
	* @param offsetX - starting index for `X`
	* @param xnorm - `xnorm`
	* @returns result
	*/
	strided( ltranl: boolean, ltranr: boolean, isgn: string, n1: number, n2: number, TL: Float64Array, strideTL1: number, strideTL2: number, offsetTL: number, TR: Float64Array, strideTR1: number, strideTR2: number, offsetTR: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number, scale: number, X: Float64Array, strideX1: number, strideX2: number, offsetX: number, xnorm: number ): Float64Array;
}

/**
* Solves for the N1-by-N2 matrix X in:.
*/
declare var dlasy2: Routine;


// EXPORTS //

export = dlasy2;
