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
* Interface describing `dlarmm`.
*/
interface Routine {
	/**
	* Compute a safe BLAS-style constant for scaling matrix norms
	*
	* @param anorm - anorm
	* @param bnorm - bnorm
	* @param cnorm - cnorm
	* @returns result
	*/
	( anorm: number, bnorm: number, cnorm: number ): number;

	/**
	* Compute a safe BLAS-style constant for scaling matrix norms, using alternative indexing semantics.
	*
	* @param anorm - anorm
	* @param bnorm - bnorm
	* @param cnorm - cnorm
	* @returns result
	*/
	strided( anorm: number, bnorm: number, cnorm: number ): number;
}

/**
* Compute a safe BLAS-style constant for scaling matrix norms
*/
declare var dlarmm: Routine;


// EXPORTS //

export = dlarmm;
