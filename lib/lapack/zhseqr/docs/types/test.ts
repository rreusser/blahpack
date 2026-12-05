/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zhseqr = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zhseqr( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zhseqr( 10 ); // $ExpectError
	zhseqr( true ); // $ExpectError
	zhseqr( false ); // $ExpectError
	zhseqr( null ); // $ExpectError
	zhseqr( undefined ); // $ExpectError
	zhseqr( [] ); // $ExpectError
	zhseqr( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zhseqr(); // $ExpectError
}
