/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgeev = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgeev( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dgeev( 10 ); // $ExpectError
	dgeev( true ); // $ExpectError
	dgeev( false ); // $ExpectError
	dgeev( null ); // $ExpectError
	dgeev( undefined ); // $ExpectError
	dgeev( [] ); // $ExpectError
	dgeev( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgeev(); // $ExpectError
}
