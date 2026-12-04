/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasv2 = require( './index' );


// TESTS //

// The function returns a void...
{
	dlasv2( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlasv2( '10' ); // $ExpectError
	dlasv2( true ); // $ExpectError
	dlasv2( false ); // $ExpectError
	dlasv2( null ); // $ExpectError
	dlasv2( undefined ); // $ExpectError
	dlasv2( [] ); // $ExpectError
	dlasv2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlasv2(); // $ExpectError
}
