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
* Interface describing `ieeeck`.
*/
interface Routine {
	/**
	* Checks whether infinity and NaN arithmetic is safe.
	*
	* @param ispec - `0` checks infinity arithmetic only; any other value also checks NaN arithmetic
	* @param zero - the value `0.0` (rounded to single precision, as the reference's `REAL` argument)
	* @param one - the value `1.0` (rounded to single precision)
	* @returns `1` if the arithmetic is safe, `0` otherwise
	*
	* @example
	* var v = ieeeck( 1, 0.0, 1.0 );
	* // returns 1
	*/
	( ispec: number, zero: number, one: number ): number;

	/**
	* Checks whether infinity and NaN arithmetic is safe, using alternative indexing semantics.
	*
	* @param ispec - `0` checks infinity arithmetic only; any other value also checks NaN arithmetic
	* @param zero - the value `0.0` (rounded to single precision, as the reference's `REAL` argument)
	* @param one - the value `1.0` (rounded to single precision)
	* @returns `1` if the arithmetic is safe, `0` otherwise
	*
	* @example
	* var v = ieeeck.strided( 1, 0.0, 1.0 );
	* // returns 1
	*/
	strided( ispec: number, zero: number, one: number ): number;
}

/**
* Checks whether infinity and NaN arithmetic is safe.
*
* @param ispec - `0` checks infinity arithmetic only; any other value also checks NaN arithmetic
* @param zero - the value `0.0` (rounded to single precision, as the reference's `REAL` argument)
* @param one - the value `1.0` (rounded to single precision)
* @returns `1` if the arithmetic is safe, `0` otherwise
*
* @example
* var v = ieeeck( 1, 0.0, 1.0 );
* // returns 1
*/
declare var ieeeck: Routine;


// EXPORTS //

export = ieeeck;
