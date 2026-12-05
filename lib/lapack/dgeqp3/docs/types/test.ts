/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgeqp3 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgeqp3( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dgeqp3( '10' ); // $ExpectError
	dgeqp3( true ); // $ExpectError
	dgeqp3( false ); // $ExpectError
	dgeqp3( null ); // $ExpectError
	dgeqp3( undefined ); // $ExpectError
	dgeqp3( [] ); // $ExpectError
	dgeqp3( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgeqp3(); // $ExpectError
}
