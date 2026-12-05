/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zhfrk = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zhfrk( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zhfrk( 10 ); // $ExpectError
	zhfrk( true ); // $ExpectError
	zhfrk( false ); // $ExpectError
	zhfrk( null ); // $ExpectError
	zhfrk( undefined ); // $ExpectError
	zhfrk( [] ); // $ExpectError
	zhfrk( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zhfrk(); // $ExpectError
}
