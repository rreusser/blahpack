/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dggsvd3 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dggsvd3( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dggsvd3( 10 ); // $ExpectError
	dggsvd3( true ); // $ExpectError
	dggsvd3( false ); // $ExpectError
	dggsvd3( null ); // $ExpectError
	dggsvd3( undefined ); // $ExpectError
	dggsvd3( [] ); // $ExpectError
	dggsvd3( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dggsvd3(); // $ExpectError
}
