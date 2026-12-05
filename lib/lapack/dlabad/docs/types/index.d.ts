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
* Interface describing `dlabad`.
*/
interface Routine {
	/**
	* Adjusts the underflow and overflow thresholds if the exponent range is very large (no-op on IEEE-754 machines).
	*
	* @param small - `small`
	* @param large - `large`
	* @returns result
	*/
	( small: number, large: number ): void;

	/**
	* Adjusts the underflow and overflow thresholds if the exponent range is very large (no-op on IEEE-754 machines) using alternative indexing semantics.
	*
	* @param small - `small`
	* @param large - `large`
	* @returns result
	*/
	strided( small: number, large: number ): void;
}

/**
* Adjusts the underflow and overflow thresholds if the exponent range is very large (no-op on IEEE-754 machines).
*/
declare var dlabad: Routine;


// EXPORTS //

export = dlabad;
