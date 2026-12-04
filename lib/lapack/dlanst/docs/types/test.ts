/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlanst = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlanst( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dlanst( 10 ); // $ExpectError
	dlanst( true ); // $ExpectError
	dlanst( false ); // $ExpectError
	dlanst( null ); // $ExpectError
	dlanst( undefined ); // $ExpectError
	dlanst( [] ); // $ExpectError
	dlanst( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlanst(); // $ExpectError
}
