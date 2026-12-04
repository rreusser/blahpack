/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from ARPACK (arpack-ng 3.9.1), Copyright (c) 1996-2008 Rice
* University. Developed by D.C. Sorensen, R.B. Lehoucq, C. Yang, and
* K. Maschhoff, under the BSD-3-Clause license. See LICENSE.txt in the
* repository root for the full license text and upstream attribution.
*/

// TypeScript Version: 4.1

/// <reference types="@stdlib/types"/>



/**
* Interface describing `dsconv`.
*/
interface Routine {
	/**
	* Counts the number of "converged" Ritz values for the symmetric Lanczos/Arnoldi eigenvalue iteration.
	*
	* @param N - number of Ritz values to check for convergence
	* @param ritz - Ritz values to be checked for convergence
	* @param strideRITZ - stride length for `ritz`
	* @param bounds - Ritz estimates associated with the Ritz values in `ritz`
	* @param strideBOUNDS - stride length for `bounds`
	* @param tol - desired relative accuracy for a Ritz value to be considered "converged"
	* @returns number of "converged" Ritz values
	*/
	( N: number, ritz: Float64Array, strideRITZ: number, bounds: Float64Array, strideBOUNDS: number, tol: number ): number;

	/**
	* Counts the number of "converged" Ritz values for the symmetric Lanczos/Arnoldi eigenvalue iteration, using alternative indexing semantics.
	*
	* @param N - number of Ritz values to check for convergence
	* @param ritz - Ritz values to be checked for convergence
	* @param strideRITZ - stride length for `ritz`
	* @param offsetRITZ - starting index for `ritz`
	* @param bounds - Ritz estimates associated with the Ritz values in `ritz`
	* @param strideBOUNDS - stride length for `bounds`
	* @param offsetBOUNDS - starting index for `bounds`
	* @param tol - desired relative accuracy for a Ritz value to be considered "converged"
	* @returns number of "converged" Ritz values
	*/
	strided( N: number, ritz: Float64Array, strideRITZ: number, offsetRITZ: number, bounds: Float64Array, strideBOUNDS: number, offsetBOUNDS: number, tol: number ): number;
}

/**
* Convergence test for the symmetric Lanczos/Arnoldi eigenvalue iteration.
*/
declare var dsconv: Routine;


// EXPORTS //

export = dsconv;
