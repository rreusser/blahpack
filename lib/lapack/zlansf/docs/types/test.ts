/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlansf = require( './index' );


// TESTS //

// The function returns a number...
{
	zlansf( 'no-transpose' ); // $ExpectType number
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zlansf( 10 ); // $ExpectError
	zlansf( true ); // $ExpectError
	zlansf( false ); // $ExpectError
	zlansf( null ); // $ExpectError
	zlansf( undefined ); // $ExpectError
	zlansf( [] ); // $ExpectError
	zlansf( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlansf(); // $ExpectError
}
