/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgebal = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zgebal( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zgebal( 10 ); // $ExpectError
	zgebal( true ); // $ExpectError
	zgebal( false ); // $ExpectError
	zgebal( null ); // $ExpectError
	zgebal( undefined ); // $ExpectError
	zgebal( [] ); // $ExpectError
	zgebal( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgebal(); // $ExpectError
}
