/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsyevx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dsyevx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dsyevx( 10 ); // $ExpectError
	dsyevx( true ); // $ExpectError
	dsyevx( false ); // $ExpectError
	dsyevx( null ); // $ExpectError
	dsyevx( undefined ); // $ExpectError
	dsyevx( [] ); // $ExpectError
	dsyevx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dsyevx(); // $ExpectError
}
