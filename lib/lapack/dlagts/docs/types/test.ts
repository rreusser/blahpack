/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlagts = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlagts( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dlagts( 10 ); // $ExpectError
	dlagts( true ); // $ExpectError
	dlagts( false ); // $ExpectError
	dlagts( null ); // $ExpectError
	dlagts( undefined ); // $ExpectError
	dlagts( [] ); // $ExpectError
	dlagts( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlagts(); // $ExpectError
}
