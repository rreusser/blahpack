/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgtts2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgtts2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dgtts2( '10' ); // $ExpectError
	dgtts2( true ); // $ExpectError
	dgtts2( false ); // $ExpectError
	dgtts2( null ); // $ExpectError
	dgtts2( undefined ); // $ExpectError
	dgtts2( [] ); // $ExpectError
	dgtts2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgtts2(); // $ExpectError
}
