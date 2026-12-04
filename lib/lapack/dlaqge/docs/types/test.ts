/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaqge = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaqge( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlaqge( '10' ); // $ExpectError
	dlaqge( true ); // $ExpectError
	dlaqge( false ); // $ExpectError
	dlaqge( null ); // $ExpectError
	dlaqge( undefined ); // $ExpectError
	dlaqge( [] ); // $ExpectError
	dlaqge( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaqge(); // $ExpectError
}
