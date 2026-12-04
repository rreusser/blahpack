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
* Interface describing `dlagv2`.
*/
interface Routine {
	/**
	* Computes the Generalized Schur factorization of a real 2-by-2 matrix pencil (A,B) where B is upper triangular.
	*
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param B - `B`
	* @param LDB - leading dimension of `B`
	* @param alphar - `alphar`
	* @param alphai - `alphai`
	* @param beta - scalar constant
	* @returns result
	*/
	( A: Float64Array, LDA: number, B: Float64Array, LDB: number, alphar: Float64Array, alphai: Float64Array, beta: Float64Array ): Float64Array;

	/**
	* Computes the Generalized Schur factorization of a real 2-by-2 matrix pencil (A,B) where B is upper triangular using alternative indexing semantics.
	*
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param B - `B`
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @param alphar - `alphar`
	* @param strideALPHAR - stride of `ALPHAR`
	* @param offsetALPHAR - starting index for `ALPHAR`
	* @param alphai - `alphai`
	* @param strideALPHAI - stride of `ALPHAI`
	* @param offsetALPHAI - starting index for `ALPHAI`
	* @param beta - scalar constant
	* @param strideBETA - stride of `BETA`
	* @param offsetBETA - starting index for `BETA`
	* @returns result
	*/
	strided( A: Float64Array, strideA1: number, strideA2: number, offsetA: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number, alphar: Float64Array, strideALPHAR: number, offsetALPHAR: number, alphai: Float64Array, strideALPHAI: number, offsetALPHAI: number, beta: Float64Array, strideBETA: number, offsetBETA: number ): Float64Array;
}

/**
* Computes the Generalized Schur factorization of a real 2-by-2 matrix pencil (A,B) where B is upper triangular.
*/
declare var dlagv2: Routine;


// EXPORTS //

export = dlagv2;
