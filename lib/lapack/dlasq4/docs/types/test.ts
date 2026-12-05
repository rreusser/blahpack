/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasq4 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlasq4( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlasq4( '10' ); // $ExpectError
	dlasq4( true ); // $ExpectError
	dlasq4( false ); // $ExpectError
	dlasq4( null ); // $ExpectError
	dlasq4( undefined ); // $ExpectError
	dlasq4( [] ); // $ExpectError
	dlasq4( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlasq4(); // $ExpectError
}
