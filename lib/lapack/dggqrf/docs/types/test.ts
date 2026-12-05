/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dggqrf = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dggqrf( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dggqrf( '10' ); // $ExpectError
	dggqrf( true ); // $ExpectError
	dggqrf( false ); // $ExpectError
	dggqrf( null ); // $ExpectError
	dggqrf( undefined ); // $ExpectError
	dggqrf( [] ); // $ExpectError
	dggqrf( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dggqrf(); // $ExpectError
}
