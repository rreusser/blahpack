/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaev2 = require( './index' );


// TESTS //

// The function returns a Dlaev2Result...
{
	dlaev2( 10 ); // $ExpectType Dlaev2Result
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlaev2( '10' ); // $ExpectError
	dlaev2( true ); // $ExpectError
	dlaev2( false ); // $ExpectError
	dlaev2( null ); // $ExpectError
	dlaev2( undefined ); // $ExpectError
	dlaev2( [] ); // $ExpectError
	dlaev2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaev2(); // $ExpectError
}
