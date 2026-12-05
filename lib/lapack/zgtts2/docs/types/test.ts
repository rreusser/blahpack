/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgtts2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zgtts2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zgtts2( '10' ); // $ExpectError
	zgtts2( true ); // $ExpectError
	zgtts2( false ); // $ExpectError
	zgtts2( null ); // $ExpectError
	zgtts2( undefined ); // $ExpectError
	zgtts2( [] ); // $ExpectError
	zgtts2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgtts2(); // $ExpectError
}
