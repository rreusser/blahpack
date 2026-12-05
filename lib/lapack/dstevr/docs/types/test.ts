/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dstevr = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dstevr( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dstevr( 10 ); // $ExpectError
	dstevr( true ); // $ExpectError
	dstevr( false ); // $ExpectError
	dstevr( null ); // $ExpectError
	dstevr( undefined ); // $ExpectError
	dstevr( [] ); // $ExpectError
	dstevr( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dstevr(); // $ExpectError
}
