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
* Interface describing `dlartg`.
*/
interface Routine {
	/**
	* Generates a plane rotation with real cosine and real sine.
	*
	* @param f - first component of the vector to be rotated
	* @param g - second component of the vector to be rotated
	* @param out - output array
	* @returns output array
	*
	* @example
	* var Float64Array = require( '@stdlib/array/float64' );
	*
	* var out = new Float64Array( 3 );
	* dlartg( 3.0, 4.0, out );
	* // returns <Float64Array>[ 0.6, 0.8, 5.0 ]
	*/
	( f: number, g: number, out: Float64Array ): Float64Array;

	/**
	* Generates a plane rotation with real cosine and real sine, using alternative indexing semantics.
	*
	* @param f - first component of the vector to be rotated
	* @param g - second component of the vector to be rotated
	* @param out - output array
	* @returns output array
	*
	* @example
	* var Float64Array = require( '@stdlib/array/float64' );
	*
	* var out = new Float64Array( 3 );
	* dlartg.strided( 3.0, 4.0, out );
	* // returns <Float64Array>[ 0.6, 0.8, 5.0 ]
	*/
	strided( f: number, g: number, out: Float64Array ): Float64Array;
}

/**
* Generates a plane rotation with real cosine and real sine.
*
* @param f - first component of the vector to be rotated
* @param g - second component of the vector to be rotated
* @param out - output array
* @returns output array
*
* @example
* var Float64Array = require( '@stdlib/array/float64' );
*
* var out = new Float64Array( 3 );
* dlartg( 3.0, 4.0, out );
* // returns <Float64Array>[ 0.6, 0.8, 5.0 ]
*/
declare var dlartg: Routine;


// EXPORTS //

export = dlartg;
