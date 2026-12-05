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

/// <reference types="@stdlib/types"/>



/**
* Interface describing `ddisna`.
*/
interface Routine {
	/**
	* Compute the reciprocal condition numbers for the eigenvectors of a real symmetric or complex Hermitian matrix
	*
	* @param job - specifies the operation type
	* @param M - number of rows
	* @param N - number of columns
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param SEP - output array
	* @param strideSEP - stride length for `SEP`
	* @returns result
	*/
	( job: string, M: number, N: number, d: Float64Array, strideD: number, SEP: Float64Array, strideSEP: number ): Float64Array;

	/**
	* Compute the reciprocal condition numbers for the eigenvectors of a real symmetric or complex Hermitian matrix, using alternative indexing semantics.
	*
	* @param job - specifies the operation type
	* @param M - number of rows
	* @param N - number of columns
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `D`
	* @param SEP - output array
	* @param strideSEP - stride length for `SEP`
	* @param offsetSEP - starting index for `SEP`
	* @returns result
	*/
	strided( job: string, M: number, N: number, d: Float64Array, strideD: number, offsetD: number, SEP: Float64Array, strideSEP: number, offsetSEP: number ): Float64Array;
}

/**
* Compute the reciprocal condition numbers for the eigenvectors of a real symmetric or complex Hermitian matrix
*/
declare var ddisna: Routine;


// EXPORTS //

export = ddisna;
