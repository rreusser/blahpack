/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaln2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaln2( true ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a boolean...
{
	dlaln2( '10' ); // $ExpectError
	dlaln2( 10 ); // $ExpectError
	dlaln2( null ); // $ExpectError
	dlaln2( undefined ); // $ExpectError
	dlaln2( [] ); // $ExpectError
	dlaln2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaln2(); // $ExpectError
}
