/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlapll = require( './index' );


// TESTS //

// The function returns a void...
{
	dlapll( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlapll( '10' ); // $ExpectError
	dlapll( true ); // $ExpectError
	dlapll( false ); // $ExpectError
	dlapll( null ); // $ExpectError
	dlapll( undefined ); // $ExpectError
	dlapll( [] ); // $ExpectError
	dlapll( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlapll(); // $ExpectError
}
