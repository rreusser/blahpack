/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaisnan = require( './index' );


// TESTS //

// The function returns a number...
{
	dlaisnan( 10 ); // $ExpectType number
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlaisnan( '10' ); // $ExpectError
	dlaisnan( true ); // $ExpectError
	dlaisnan( false ); // $ExpectError
	dlaisnan( null ); // $ExpectError
	dlaisnan( undefined ); // $ExpectError
	dlaisnan( [] ); // $ExpectError
	dlaisnan( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaisnan(); // $ExpectError
}
