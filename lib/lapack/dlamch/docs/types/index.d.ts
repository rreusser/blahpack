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
* Interface describing `dlamch`.
*/
interface Routine {
	/**
	* Determines double-precision machine parameters.
	*
	* @param cmach - `cmach`
	* @returns result
	*/
	( cmach: string ): Float64Array;
}

/**
* Determines double-precision machine parameters.
*/
declare var dlamch: Routine;


// EXPORTS //

export = dlamch;
