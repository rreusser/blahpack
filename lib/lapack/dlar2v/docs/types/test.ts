/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlar2v = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlar2v( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlar2v( '10' ); // $ExpectError
	dlar2v( true ); // $ExpectError
	dlar2v( false ); // $ExpectError
	dlar2v( null ); // $ExpectError
	dlar2v( undefined ); // $ExpectError
	dlar2v( [] ); // $ExpectError
	dlar2v( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlar2v(); // $ExpectError
}
