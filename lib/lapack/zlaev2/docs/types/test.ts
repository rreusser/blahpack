/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlaev2 = require( './index' );


// TESTS //

// The function returns a void...
{
	zlaev2( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlaev2( '10' ); // $ExpectError
	zlaev2( true ); // $ExpectError
	zlaev2( false ); // $ExpectError
	zlaev2( null ); // $ExpectError
	zlaev2( undefined ); // $ExpectError
	zlaev2( [] ); // $ExpectError
	zlaev2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlaev2(); // $ExpectError
}
