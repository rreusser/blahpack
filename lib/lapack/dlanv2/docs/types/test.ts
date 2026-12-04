/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlanv2 = require( './index' );


// TESTS //

// The function returns a void...
{
	dlanv2( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlanv2( '10' ); // $ExpectError
	dlanv2( true ); // $ExpectError
	dlanv2( false ); // $ExpectError
	dlanv2( null ); // $ExpectError
	dlanv2( undefined ); // $ExpectError
	dlanv2( [] ); // $ExpectError
	dlanv2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlanv2(); // $ExpectError
}
