/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgelss = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zgelss( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zgelss( '10' ); // $ExpectError
	zgelss( true ); // $ExpectError
	zgelss( false ); // $ExpectError
	zgelss( null ); // $ExpectError
	zgelss( undefined ); // $ExpectError
	zgelss( [] ); // $ExpectError
	zgelss( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgelss(); // $ExpectError
}
