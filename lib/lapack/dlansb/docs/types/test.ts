/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlansb = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlansb( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dlansb( 10 ); // $ExpectError
	dlansb( true ); // $ExpectError
	dlansb( false ); // $ExpectError
	dlansb( null ); // $ExpectError
	dlansb( undefined ); // $ExpectError
	dlansb( [] ); // $ExpectError
	dlansb( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlansb(); // $ExpectError
}
