/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlar2v = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlar2v( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlar2v( '10' ); // $ExpectError
	zlar2v( true ); // $ExpectError
	zlar2v( false ); // $ExpectError
	zlar2v( null ); // $ExpectError
	zlar2v( undefined ); // $ExpectError
	zlar2v( [] ); // $ExpectError
	zlar2v( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlar2v(); // $ExpectError
}
