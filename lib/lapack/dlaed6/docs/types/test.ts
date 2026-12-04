/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaed6 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaed6( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlaed6( '10' ); // $ExpectError
	dlaed6( true ); // $ExpectError
	dlaed6( false ); // $ExpectError
	dlaed6( null ); // $ExpectError
	dlaed6( undefined ); // $ExpectError
	dlaed6( [] ); // $ExpectError
	dlaed6( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaed6(); // $ExpectError
}
