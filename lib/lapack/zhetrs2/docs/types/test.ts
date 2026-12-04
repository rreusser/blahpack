/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zhetrs2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zhetrs2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zhetrs2( '10' ); // $ExpectError
	zhetrs2( true ); // $ExpectError
	zhetrs2( false ); // $ExpectError
	zhetrs2( null ); // $ExpectError
	zhetrs2( undefined ); // $ExpectError
	zhetrs2( [] ); // $ExpectError
	zhetrs2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zhetrs2(); // $ExpectError
}
