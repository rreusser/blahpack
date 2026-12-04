/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlapy3 = require( './index' );


// TESTS //

// The function returns a number...
{
	dlapy3( 10 ); // $ExpectType number
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlapy3( '10' ); // $ExpectError
	dlapy3( true ); // $ExpectError
	dlapy3( false ); // $ExpectError
	dlapy3( null ); // $ExpectError
	dlapy3( undefined ); // $ExpectError
	dlapy3( [] ); // $ExpectError
	dlapy3( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlapy3(); // $ExpectError
}
