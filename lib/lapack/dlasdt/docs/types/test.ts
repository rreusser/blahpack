/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasdt = require( './index' );


// TESTS //

// The function returns a void...
{
	dlasdt( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlasdt( '10' ); // $ExpectError
	dlasdt( true ); // $ExpectError
	dlasdt( false ); // $ExpectError
	dlasdt( null ); // $ExpectError
	dlasdt( undefined ); // $ExpectError
	dlasdt( [] ); // $ExpectError
	dlasdt( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlasdt(); // $ExpectError
}
