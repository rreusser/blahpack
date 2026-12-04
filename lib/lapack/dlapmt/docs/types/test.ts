/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlapmt = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlapmt( true ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a boolean...
{
	dlapmt( '10' ); // $ExpectError
	dlapmt( 10 ); // $ExpectError
	dlapmt( null ); // $ExpectError
	dlapmt( undefined ); // $ExpectError
	dlapmt( [] ); // $ExpectError
	dlapmt( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlapmt(); // $ExpectError
}
