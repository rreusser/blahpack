/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zrscl = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zrscl( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zrscl( '10' ); // $ExpectError
	zrscl( true ); // $ExpectError
	zrscl( false ); // $ExpectError
	zrscl( null ); // $ExpectError
	zrscl( undefined ); // $ExpectError
	zrscl( [] ); // $ExpectError
	zrscl( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zrscl(); // $ExpectError
}
