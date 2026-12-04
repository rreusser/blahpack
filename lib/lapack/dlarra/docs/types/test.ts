/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlarra = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlarra( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlarra( '10' ); // $ExpectError
	dlarra( true ); // $ExpectError
	dlarra( false ); // $ExpectError
	dlarra( null ); // $ExpectError
	dlarra( undefined ); // $ExpectError
	dlarra( [] ); // $ExpectError
	dlarra( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlarra(); // $ExpectError
}
