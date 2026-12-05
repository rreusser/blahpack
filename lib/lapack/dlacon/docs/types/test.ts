/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlacon = require( './index' );


// TESTS //

// The function returns a void...
{
	dlacon( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlacon( '10' ); // $ExpectError
	dlacon( true ); // $ExpectError
	dlacon( false ); // $ExpectError
	dlacon( null ); // $ExpectError
	dlacon( undefined ); // $ExpectError
	dlacon( [] ); // $ExpectError
	dlacon( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlacon(); // $ExpectError
}
