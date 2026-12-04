/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zunghr = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zunghr( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zunghr( '10' ); // $ExpectError
	zunghr( true ); // $ExpectError
	zunghr( false ); // $ExpectError
	zunghr( null ); // $ExpectError
	zunghr( undefined ); // $ExpectError
	zunghr( [] ); // $ExpectError
	zunghr( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zunghr(); // $ExpectError
}
