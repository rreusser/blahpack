/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dstein = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dstein( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dstein( '10' ); // $ExpectError
	dstein( true ); // $ExpectError
	dstein( false ); // $ExpectError
	dstein( null ); // $ExpectError
	dstein( undefined ); // $ExpectError
	dstein( [] ); // $ExpectError
	dstein( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dstein(); // $ExpectError
}
