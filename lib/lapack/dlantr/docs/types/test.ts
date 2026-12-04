/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlantr = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlantr( new Float64Array( 25 ) ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a Float64Array...
{
	dlantr( '10' ); // $ExpectError
	dlantr( 10 ); // $ExpectError
	dlantr( true ); // $ExpectError
	dlantr( false ); // $ExpectError
	dlantr( null ); // $ExpectError
	dlantr( undefined ); // $ExpectError
	dlantr( [] ); // $ExpectError
	dlantr( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlantr(); // $ExpectError
}
