/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dhseqr = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dhseqr( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dhseqr( 10 ); // $ExpectError
	dhseqr( true ); // $ExpectError
	dhseqr( false ); // $ExpectError
	dhseqr( null ); // $ExpectError
	dhseqr( undefined ); // $ExpectError
	dhseqr( [] ); // $ExpectError
	dhseqr( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dhseqr(); // $ExpectError
}
