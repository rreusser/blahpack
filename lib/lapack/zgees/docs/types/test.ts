/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgees = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zgees( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zgees( 10 ); // $ExpectError
	zgees( true ); // $ExpectError
	zgees( false ); // $ExpectError
	zgees( null ); // $ExpectError
	zgees( undefined ); // $ExpectError
	zgees( [] ); // $ExpectError
	zgees( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgees(); // $ExpectError
}
