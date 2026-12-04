/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlaesy = require( './index' );


// TESTS //

// The function returns a void...
{
	zlaesy( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlaesy( '10' ); // $ExpectError
	zlaesy( true ); // $ExpectError
	zlaesy( false ); // $ExpectError
	zlaesy( null ); // $ExpectError
	zlaesy( undefined ); // $ExpectError
	zlaesy( [] ); // $ExpectError
	zlaesy( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlaesy(); // $ExpectError
}
