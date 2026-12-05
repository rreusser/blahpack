/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasy2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlasy2( true ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a boolean...
{
	dlasy2( '10' ); // $ExpectError
	dlasy2( 10 ); // $ExpectError
	dlasy2( null ); // $ExpectError
	dlasy2( undefined ); // $ExpectError
	dlasy2( [] ); // $ExpectError
	dlasy2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlasy2(); // $ExpectError
}
