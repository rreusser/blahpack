/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlantb = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlantb( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dlantb( 10 ); // $ExpectError
	dlantb( true ); // $ExpectError
	dlantb( false ); // $ExpectError
	dlantb( null ); // $ExpectError
	dlantb( undefined ); // $ExpectError
	dlantb( [] ); // $ExpectError
	dlantb( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlantb(); // $ExpectError
}
